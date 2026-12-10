//! The checks on the workings of the collision step: what it keeps, what it
//! counts, and what it refuses.

mod common;

use common::{assert_close, energy, gas_at_rest, mean_and_error, momentum};
use hdsmc::gas::{GasModel, HardSpheres, MaxwellMolecules, VariableHardSpheres};
use hdsmc::probabilities::{Exact, Probabilities, Series};
use hdsmc::random::Rng;
use hdsmc::step::{Cell, CollisionStep, StepError};
use hdsmc::vector::Vector;
use hdsmc::{Carry, HDsmc};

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

/// The particles in each group at the end of the last step.
fn populations<P: Probabilities>(step: &HDsmc<P>) -> Vec<usize> {
    let mut populations = vec![0; step.probabilities().highest_group() + 1];
    for &group in step.groups() {
        populations[usize::from(group)] += 1;
    }
    populations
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
fn the_number_density_follows_from_the_cell() {
    let mut velocities = vec![[0.0; 3]; 500];
    let cell = Cell::new(&mut velocities, 2.0, 1e10);
    assert_close(cell.number_density, 500.0 * 1e10 / 2.0, 1e-3);
}

#[test]
fn the_collision_fraction_is_computed_from_the_cell_the_gas_and_the_time_step() {
    let mut rng = Rng::new(1);
    let mut velocities = gas_at_rest(1000, [1.0; 3], &mut rng);

    // n = 1000 × 3 / 6000 = 0.5, σ_T c_r = 4, Δt = 0.1.
    let gas = MaxwellMolecules::new(4.0);
    let report = HDsmc::of_order(2)
        .collide(
            Cell::new(&mut velocities, 6000.0, 3.0),
            &mut Carry::default(),
            0.1,
            &gas,
            &mut rng,
        )
        .unwrap();
    assert_close(report.bound, 4.0, 0.0);
    assert_close(report.collision_fraction, 0.5 * 4.0 * 0.1, 1e-15);

    // For hard spheres the bound is taken from the particles.
    let gas = HardSpheres::new(2.0);
    let bound = gas.bound(&velocities);
    let report = HDsmc::of_order(2)
        .collide(
            Cell::new(&mut velocities, 6000.0, 3.0),
            &mut Carry::default(),
            0.01,
            &gas,
            &mut rng,
        )
        .unwrap();
    assert_close(report.bound, bound, 0.0);
    assert_close(report.collision_fraction, 0.5 * bound * 0.01, 1e-15);

    // A margin multiplies the bound, and the collision fraction with it.
    let with_margin = HDsmc::of_order(2)
        .with_bound_margin(1.5)
        .collide(
            Cell::new(&mut velocities.clone(), 6000.0, 3.0),
            &mut Carry::default(),
            0.01,
            &gas,
            &mut rng,
        )
        .unwrap();
    let bound = gas.bound(&velocities);
    assert_close(with_margin.bound, 1.5 * bound, 1e-12);
    assert_close(
        with_margin.collision_fraction,
        0.5 * 1.5 * bound * 0.01,
        1e-12,
    );
}

#[test]
fn momentum_and_energy_are_kept_to_rounding() {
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
        for order in 1..=6 {
            let mut rng = Rng::new(order as u64);
            let mut velocities = gas_at_rest(2000, [2.2, 0.4, 0.4], &mut rng);
            for velocity in &mut velocities {
                velocity[0] += 3.0;
            }
            let momentum_before = momentum(&velocities);
            let energy_before = energy(&velocities);

            let mut step = HDsmc::of_order(order);
            let mut memory = Carry::default();
            let longest = step.probabilities().longest_step();
            for _ in 0..25 {
                // Half the longest step, whatever the bound is now.
                let time_step = 0.5 * longest / gas.bound(&velocities);
                step.collide(cell(&mut velocities), &mut memory, time_step, gas, &mut rng)
                    .unwrap();
            }

            let momentum_after = momentum(&velocities);
            for axis in 0..3 {
                assert!(
                    (momentum_after[axis] - momentum_before[axis]).abs() < 1e-9,
                    "{name}, order {order}: momentum along {axis} went from {} to {}",
                    momentum_before[axis],
                    momentum_after[axis]
                );
            }
            let energy_after = energy(&velocities);
            assert!(
                (energy_after / energy_before - 1.0).abs() < 1e-12,
                "{name}, order {order}: energy went from {energy_before} to {energy_after}"
            );
        }
    }
}

#[test]
fn second_order_with_1000_particles_makes_105_and_45_collisions() {
    let mut rng = Rng::new(7);
    let mut velocities = gas_at_rest(1000, [1.0; 3], &mut rng);
    let mut step = HDsmc::of_order(2);
    let mut memory = Carry::default();
    let report = step
        .collide(
            cell(&mut velocities),
            &mut memory,
            0.3,
            &maxwell(),
            &mut rng,
        )
        .unwrap();

    assert_close(report.collision_fraction, 0.3, 1e-15);
    assert_eq!(step.collisions_per_round(), [105, 45]);
    assert_eq!(report.collisions, 150);
    assert_eq!(report.dummy_collisions, 0);
    assert_eq!(report.collisions_not_made, 0);
    assert_eq!(report.above_the_bound, 0);

    // 745 untouched, 2 × 105 - 45 = 165 that collided once, and 90 that
    // carry two collisions: N times the shares of the second order.
    assert_eq!(populations(&step), [745, 165, 90]);
}

#[test]
fn every_step_leaves_each_group_its_share_to_within_a_few_particles() {
    let particles = 4321;
    for order in 1..=6 {
        let series = Series::new(order);
        for part_of_the_longest in [0.3, 0.8, 1.0] {
            let zeta = part_of_the_longest * series.longest_step();
            let shares = series.shares(zeta);

            let mut rng = Rng::new(100 + order as u64);
            let mut velocities = gas_at_rest(particles, [1.0; 3], &mut rng);
            let mut step = HDsmc::of_order(order);
            let mut memory = Carry::default();
            for _ in 0..200 {
                let report = step
                    .collide(
                        cell(&mut velocities),
                        &mut memory,
                        zeta,
                        &maxwell(),
                        &mut rng,
                    )
                    .unwrap();
                // The first order at its longest step is to leave no
                // particle out, and of an odd number one is left over.
                let left_over = usize::from(order == 1 && part_of_the_longest == 1.0);
                assert!(report.collisions_not_made <= left_over);
                assert_eq!(
                    report.collisions,
                    step.collisions_per_round().iter().sum::<usize>()
                );

                let populations = populations(&step);
                assert_eq!(populations.iter().sum::<usize>(), particles);
                // No round takes a particle out of the last group.
                assert_eq!(
                    populations[order],
                    2 * step.collisions_per_round()[order - 1]
                );
                // A group is left with the whole number nearest to its
                // share and what it is owed (three particles at most), and
                // with two more or fewer when the round makes a number even
                // for the group below.
                for group in 1..=order {
                    let share = particles as f64 * shares[group].max(0.0);
                    assert!(
                        (populations[group] as f64 - share).abs() <= 6.0,
                        "order {order}, ζ = {zeta}, group {group}: {} particles, its share is {share}",
                        populations[group]
                    );
                }
            }
        }
    }
}

#[test]
fn the_groups_hold_their_shares_of_the_particles_on_average() {
    let particles = 4321;
    let steps = 400;
    let tables: Vec<(Box<dyn Probabilities>, f64)> = vec![
        (Box::new(Series::new(1)), 0.7),
        (Box::new(Series::new(2)), 0.5),
        (Box::new(Series::new(3)), 0.4),
        (Box::new(Series::new(5)), 0.25),
        (Box::new(Exact::new(10)), 0.3),
        (Box::new(Exact::new(10)), 1.5),
        (Box::new(Exact::up_to(3.0, 1e-6)), 3.0),
    ];
    for (seed, (table, zeta)) in tables.into_iter().enumerate() {
        let shares = table.shares(zeta);
        let mut rng = Rng::new(200 + seed as u64);
        let mut velocities = gas_at_rest(particles, [1.0; 3], &mut rng);
        let mut step = HDsmc::new(table);
        let mut memory = Carry::default();

        let mut seen: Vec<Vec<f64>> = vec![Vec::new(); shares.len()];
        for _ in 0..steps {
            step.collide(
                cell(&mut velocities),
                &mut memory,
                zeta,
                &maxwell(),
                &mut rng,
            )
            .unwrap();
            for (group, population) in populations(&step).into_iter().enumerate() {
                seen[group].push(population as f64);
            }
        }

        // What a group is owed is made up at the next step and stays within
        // four particles, so over the steps a group above the first holds
        // its share to within eight particles in all, and not only to
        // within the scatter. Group 0 holds what the others leave.
        for (group, share) in shares.iter().enumerate() {
            let (mean, _) = mean_and_error(&seen[group]);
            let expected = particles as f64 * share;
            let groups = if group == 0 { shares.len() - 1 } else { 1 };
            assert!(
                (mean - expected).abs() <= (8 * groups) as f64 / steps as f64 + 1e-9,
                "ζ = {zeta}, group {group}: {mean} particles, expected {expected}"
            );
        }
    }
}

#[test]
fn every_order_makes_half_the_collision_fraction_of_collisions_for_each_particle() {
    let particles = 1001;
    let steps = 2000;
    for order in 1..=5 {
        let zeta = 0.37 * Series::new(order).longest_step() / Series::new(1).longest_step() + 0.1;
        assert!(zeta <= Series::new(order).longest_step());

        let mut rng = Rng::new(300 + order as u64);
        let mut velocities = gas_at_rest(particles, [1.0; 3], &mut rng);
        let mut step = HDsmc::of_order(order);
        let mut memory = Carry::default();
        let collisions: Vec<f64> = (0..steps)
            .map(|_| {
                let report = step
                    .collide(
                        cell(&mut velocities),
                        &mut memory,
                        zeta,
                        &maxwell(),
                        &mut rng,
                    )
                    .unwrap();
                // Every collision that the counts ask for is made here.
                assert_eq!(report.collisions_not_made, 0);
                report.collisions as f64
            })
            .collect();

        let (mean, error) = mean_and_error(&collisions);
        let expected = particles as f64 * zeta / 2.0;
        assert!(
            (mean - expected).abs() <= 4.0 * error,
            "order {order}: {mean} ± {error} collisions a step, expected {expected}"
        );
    }
}

#[test]
fn a_pair_that_is_turned_down_keeps_its_velocities_and_joins_its_group_all_the_same() {
    let mut rng = Rng::new(9);
    let mut velocities = gas_at_rest(1000, [1.0; 3], &mut rng);
    let before = velocities.clone();

    // n = 1 and a bound of 1, so the collision fraction is the time step.
    let mut step = HDsmc::of_order(2);
    let mut memory = Carry::default();
    let report = step
        .collide(
            cell(&mut velocities),
            &mut memory,
            0.3,
            &NeverCollides,
            &mut rng,
        )
        .unwrap();

    assert_eq!(velocities, before);
    assert_eq!(report.collisions, 150);
    assert_eq!(report.dummy_collisions, 150);
    assert_eq!(populations(&step), [745, 165, 90]);
}

#[test]
fn a_step_that_is_too_long_is_refused_and_the_cell_left_as_it_was() {
    let mut rng = Rng::new(10);
    let mut velocities = gas_at_rest(1000, [1.0; 3], &mut rng);
    let before = velocities.clone();

    // The third order takes a collision fraction of 0.5 at most.
    let mut step = HDsmc::of_order(3);
    let mut memory = Carry::default();
    let error = step
        .collide(
            cell(&mut velocities),
            &mut memory,
            0.6,
            &maxwell(),
            &mut rng,
        )
        .unwrap_err();
    match error {
        StepError::StepTooLong {
            collision_fraction,
            longest_step,
        } => {
            assert_close(collision_fraction, 0.6, 1e-15);
            assert_close(longest_step, 0.5, 1e-15);
        }
        other => panic!("unexpected error: {other}"),
    }
    assert_eq!(velocities, before);

    // The longest step itself is taken, for every order.
    for order in 1..=8 {
        let mut step = HDsmc::of_order(order);
        let mut memory = Carry::default();
        let longest = step.probabilities().longest_step();
        step.collide(
            cell(&mut velocities),
            &mut memory,
            longest,
            &maxwell(),
            &mut rng,
        )
        .unwrap();
    }
}

#[test]
fn a_collision_fraction_that_is_not_a_number_is_refused() {
    let mut rng = Rng::new(11);
    let mut velocities = gas_at_rest(100, [1.0; 3], &mut rng);
    let mut step = HDsmc::of_order(2);
    let mut memory = Carry::default();
    for time_step in [-0.1, f64::NAN, f64::INFINITY] {
        let error = step.collide(
            cell(&mut velocities),
            &mut memory,
            time_step,
            &maxwell(),
            &mut rng,
        );
        assert!(matches!(error, Err(StepError::NotANumber { .. })));
    }
}

#[test]
fn the_exact_weights_make_the_same_number_of_collisions_at_a_step_of_any_length() {
    // Eq. (33) holds term by term in the collision fraction, so it holds for
    // the weights that the series tends to: N ζ / 2 collisions, but for the
    // few of the groups above the cut.
    let particles = 20_000;
    for zeta in [0.1, 1.0, 3.0] {
        let mut rng = Rng::new(12);
        let mut velocities = gas_at_rest(particles, [2.2, 0.4, 0.4], &mut rng);
        let energy_before = energy(&velocities);
        let mut step = HDsmc::new(Exact::up_to(zeta, 1e-6));
        let mut memory = Carry::default();
        let collisions: Vec<f64> = (0..200)
            .map(|_| {
                let report = step
                    .collide(
                        cell(&mut velocities),
                        &mut memory,
                        zeta,
                        &maxwell(),
                        &mut rng,
                    )
                    .unwrap();
                report.collisions as f64
            })
            .collect();
        let (mean, error) = mean_and_error(&collisions);
        let expected = particles as f64 * zeta / 2.0;
        assert!(
            (mean / expected - 1.0).abs() <= 4.0 * error / expected + 1e-3,
            "ζ = {zeta}: {mean} ± {error} collisions a step, expected {expected}"
        );
        assert_close(energy(&velocities) / energy_before, 1.0, 1e-11);
    }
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

    let mut rng = Rng::new(15);
    let mut velocities = gas_at_rest(1000, [2.2, 0.4, 0.4], &mut rng);
    let before = velocities.clone();
    let mut step = HDsmc::of_order(2);
    let mut memory = Carry::default();
    let report = step
        .collide(
            cell(&mut velocities),
            &mut memory,
            0.3,
            &BoundTooLow,
            &mut rng,
        )
        .unwrap();

    assert_eq!(report.collisions, 150);
    assert_eq!(report.above_the_bound, 150);
    assert_eq!(report.dummy_collisions, 0);
    // Every particle that was taken has collided: its velocity has changed.
    for ((after, before), &group) in velocities.iter().zip(&before).zip(step.groups()) {
        assert_eq!(after == before, group == 0);
    }
    assert_close(energy(&velocities) / energy(&before), 1.0, 1e-13);
}

#[test]
fn at_the_longest_step_an_odd_number_is_made_even_and_counted() {
    // At the longest step of the third order group 2 is to be left empty.
    // The last round asks it for an odd number of particles in about half
    // of the steps, and the round that fills it makes two at a time.
    let particles = 1000;
    let zeta = Series::new(3).longest_step();
    let mut rng = Rng::new(16);
    let mut velocities = gas_at_rest(particles, [1.0; 3], &mut rng);
    let mut step = HDsmc::of_order(3);
    let mut memory = Carry::default();
    let steps = 2000;
    let (mut evened, mut last_round, mut not_empty) = (0, Vec::new(), 0);
    for _ in 0..steps {
        let report = step
            .collide(
                cell(&mut velocities),
                &mut memory,
                zeta,
                &maxwell(),
                &mut rng,
            )
            .unwrap();
        assert_eq!(report.collisions_not_made, 0);
        assert!(report.evened <= 1);
        evened += report.evened;
        last_round.push(step.collisions_per_round()[2] as f64);
        not_empty += populations(&step)[2];
        assert_eq!(report.left_odd, 0);
        assert_eq!(report.owed_let_go, 0.0);
    }
    // The group is left empty at every step, the first one too.
    assert_eq!(not_empty, 0, "{not_empty} particles were left in group 2");
    assert!(
        (steps * 2 / 5..steps * 3 / 5).contains(&evened),
        "{evened} of {steps} steps"
    );
    // One collision more and one fewer by turns: the last round makes as
    // many as its share asks, N a_3 / 2 = 62.5.
    let (mean, _) = mean_and_error(&last_round);
    assert_close(mean, 62.5, 8.0 / steps as f64);

    // Inside the longest step, where every group is to hold some
    // particles, no number has to be made even.
    let mut evened = 0;
    for _ in 0..400 {
        let report = step
            .collide(
                cell(&mut velocities),
                &mut memory,
                0.8 * zeta,
                &maxwell(),
                &mut rng,
            )
            .unwrap();
        evened += report.evened;
    }
    assert_eq!(evened, 0);
}

#[test]
fn the_same_seed_gives_the_same_result() {
    let run = |seed: u64| {
        let mut rng = Rng::new(seed);
        let mut velocities = gas_at_rest(3000, [2.2, 0.4, 0.4], &mut rng);
        let gas = HardSpheres::new(1.0);
        let mut step = HDsmc::of_order(3);
        let mut memory = Carry::default();
        for _ in 0..10 {
            let time_step = 0.4 / gas.bound(&velocities);
            step.collide(
                cell(&mut velocities),
                &mut memory,
                time_step,
                &gas,
                &mut rng,
            )
            .unwrap();
        }
        (velocities, step.groups().to_vec())
    };
    assert_eq!(run(5), run(5));
    assert_ne!(run(5), run(6));
}

#[test]
fn the_groups_last_one_step() {
    let mut rng = Rng::new(13);
    let mut velocities = gas_at_rest(1000, [1.0; 3], &mut rng);
    let mut step = HDsmc::of_order(3);
    let mut memory = Carry::default();

    step.collide(
        cell(&mut velocities),
        &mut memory,
        0.4,
        &maxwell(),
        &mut rng,
    )
    .unwrap();
    assert!(step.groups().iter().any(|&group| group > 0));

    // A step of no length makes no collision: every particle is in group 0
    // again.
    let report = step
        .collide(
            cell(&mut velocities),
            &mut memory,
            0.0,
            &maxwell(),
            &mut rng,
        )
        .unwrap();
    assert_eq!(report.collisions, 0);
    assert!(step.groups().iter().all(|&group| group == 0));
    assert_eq!(step.collisions_per_round(), [0, 0, 0]);
}

#[test]
fn a_cell_of_a_few_particles_is_handled() {
    for particles in 0..=5 {
        for order in 1..=4 {
            let mut rng = Rng::new((10 * particles + order) as u64);
            let mut velocities = gas_at_rest(particles, [1.0; 3], &mut rng);
            let momentum_before = momentum(&velocities);
            let mut step = HDsmc::of_order(order);
            let mut memory = Carry::default();
            let longest = step.probabilities().longest_step();
            for _ in 0..200 {
                let report = step
                    .collide(
                        cell(&mut velocities),
                        &mut memory,
                        longest,
                        &maxwell(),
                        &mut rng,
                    )
                    .unwrap();
                // The first round pairs particles that have not collided,
                // each at most once. The later rounds may take them again.
                assert!(2 * step.collisions_per_round()[0] <= particles);
                assert_eq!(
                    report.collisions,
                    step.collisions_per_round().iter().sum::<usize>()
                );
                assert_eq!(step.groups().len(), particles);
            }
            let momentum_after = momentum(&velocities);
            for axis in 0..3 {
                assert_close(momentum_after[axis], momentum_before[axis], 1e-12);
            }
        }
    }
}

#[test]
fn the_collisions_that_a_cell_is_too_small_for_are_counted() {
    // A collision of the second round takes a particle that has collided
    // once and one that has not: three particles at the least. A cell of
    // two can make none, and what its last group is owed for that does not
    // grow without end.
    let mut rng = Rng::new(14);
    let mut velocities = gas_at_rest(2, [1.0; 3], &mut rng);
    let mut step = HDsmc::of_order(2);
    let mut memory = Carry::default();
    let zeta = Series::new(2).longest_step();
    let mut not_made = 0;
    for _ in 0..200 {
        let report = step
            .collide(
                cell(&mut velocities),
                &mut memory,
                zeta,
                &maxwell(),
                &mut rng,
            )
            .unwrap();
        assert_eq!(step.collisions_per_round()[1], 0);
        not_made += report.collisions_not_made;
        assert!(memory.owed().iter().all(|owed| owed.abs() <= 4.0));
    }
    assert!(not_made > 0);
}

#[test]
fn a_cell_keeps_what_its_groups_are_owed_and_a_refused_step_leaves_it() {
    let mut rng = Rng::new(17);
    let mut velocities = gas_at_rest(50, [1.0; 3], &mut rng);
    let mut step = HDsmc::of_order(3);
    let mut memory = Carry::default();
    assert!(memory.owed().is_empty());

    // A step of no length and a step that is refused leave it as it was.
    step.collide(
        cell(&mut velocities),
        &mut memory,
        0.0,
        &maxwell(),
        &mut rng,
    )
    .unwrap();
    step.collide(
        cell(&mut velocities),
        &mut memory,
        0.6,
        &maxwell(),
        &mut rng,
    )
    .unwrap_err();
    assert_eq!(memory, Carry::default());

    for _ in 0..500 {
        step.collide(
            cell(&mut velocities),
            &mut memory,
            0.45,
            &maxwell(),
            &mut rng,
        )
        .unwrap();
        // One number for each group. Group 0 is owed nothing: it holds
        // what the others leave.
        assert_eq!(memory.owed().len(), 4);
        assert_eq!(memory.owed()[0], 0.0);
        assert!(memory.owed().iter().all(|owed| owed.abs() <= 3.0));
    }
    let kept = memory.clone();
    step.collide(
        cell(&mut velocities),
        &mut memory,
        0.6,
        &maxwell(),
        &mut rng,
    )
    .unwrap_err();
    assert_eq!(memory, kept);
}

#[test]
fn the_step_keeps_nothing_of_one_cell_for_another() {
    // Two cells taken in turn by one step, each with its own memory and
    // its own random numbers, come out as each does when taken alone.
    let alone = |seed: u64, particles: usize| {
        let mut rng = Rng::new(seed);
        let mut velocities = gas_at_rest(particles, [2.2, 0.4, 0.4], &mut rng);
        let mut step = HDsmc::of_order(3);
        let mut memory = Carry::default();
        for _ in 0..50 {
            step.collide(
                cell(&mut velocities),
                &mut memory,
                0.5,
                &maxwell(),
                &mut rng,
            )
            .unwrap();
        }
        (velocities, memory)
    };

    let mut step = HDsmc::of_order(3);
    let mut cells: Vec<_> = [(31, 40), (32, 75)]
        .into_iter()
        .map(|(seed, particles)| {
            let mut rng = Rng::new(seed);
            let velocities = gas_at_rest(particles, [2.2, 0.4, 0.4], &mut rng);
            (rng, velocities, Carry::default())
        })
        .collect();
    for _ in 0..50 {
        for (rng, velocities, memory) in &mut cells {
            step.collide(cell(velocities), memory, 0.5, &maxwell(), rng)
                .unwrap();
        }
    }
    assert_eq!((cells[0].1.clone(), cells[0].2.clone()), alone(31, 40));
    assert_eq!((cells[1].1.clone(), cells[1].2.clone()), alone(32, 75));
}

#[test]
fn a_cell_whose_particles_come_and_go_keeps_its_shares() {
    // As in a domain, where particles move from cell to cell between the
    // collision steps: the number of particles is another at every step,
    // and what the groups are owed is carried all the same.
    for (order, part_of_the_longest) in [(2, 1.0), (3, 1.0), (3, 0.7), (4, 1.0), (5, 0.9)] {
        let series = Series::new(order);
        let zeta = part_of_the_longest * series.longest_step();
        let shares = series.shares(zeta);

        let mut rng = Rng::new(40 + order as u64);
        let mut step = HDsmc::of_order(order);
        let mut memory = Carry::default();
        let steps = 20_000;
        let mut held = vec![0.0; order + 1];
        let mut due = vec![0.0; order + 1];
        let (mut collisions, mut collisions_due) = (Vec::new(), 0.0);
        for _ in 0..steps {
            let particles = 10 + rng.below(51) as usize;
            let mut velocities = gas_at_rest(particles, [1.0; 3], &mut rng);
            let report = step
                .collide(
                    cell(&mut velocities),
                    &mut memory,
                    zeta,
                    &maxwell(),
                    &mut rng,
                )
                .unwrap();
            assert_eq!(report.collisions_not_made, 0);
            for (group, population) in populations(&step).into_iter().enumerate() {
                held[group] += population as f64;
                due[group] += particles as f64 * shares[group].max(0.0);
            }
            collisions.push(report.collisions as f64 - 0.5 * particles as f64 * zeta);
            collisions_due += 0.5 * particles as f64 * zeta;
        }

        // Over all the steps a group has held its share to within the
        // eight particles that it can owe at the two ends.
        for group in 1..=order {
            assert!(
                (held[group] - due[group]).abs() <= 8.0 + 1e-6,
                "order {order}, group {group}: {} particles held, {} due",
                held[group],
                due[group]
            );
        }
        // And the collisions come to N ζ / 2, Eq. (33).
        let (mean, error) = mean_and_error(&collisions);
        assert!(
            mean.abs() <= 4.0 * error,
            "order {order}: {mean} ± {error} collisions a step more than the {} due",
            collisions_due / steps as f64
        );
    }
}

#[test]
fn the_first_step_of_a_cell_does_not_always_round_the_same_way() {
    // Second order, 100 particles, ζ = 0.3: the groups are to hold 74.5,
    // 16.5 and 9 particles. A cell begins owed a random part of a
    // collision, so that over many cells the first step gives these.
    let series = Series::new(2);
    let shares = series.shares(0.3);
    let mut rng = Rng::new(18);
    let mut step = HDsmc::of_order(2);
    let cells = 40_000;
    let mut seen: Vec<Vec<f64>> = vec![Vec::new(); 3];
    for _ in 0..cells {
        let mut velocities = gas_at_rest(100, [1.0; 3], &mut rng);
        step.collide(
            cell(&mut velocities),
            &mut Carry::default(),
            0.3,
            &maxwell(),
            &mut rng,
        )
        .unwrap();
        for (group, population) in populations(&step).into_iter().enumerate() {
            seen[group].push(population as f64);
        }
    }
    for (group, share) in shares.iter().enumerate() {
        let (mean, error) = mean_and_error(&seen[group]);
        assert!(
            (mean - 100.0 * share).abs() <= 4.0 * error,
            "group {group}: {mean} ± {error} particles, expected {}",
            100.0 * share
        );
        // And not the same number in every cell.
        assert!(error > 0.0);
    }
}

/// A run of every collision model with the series and with the exact
/// weights, boiled down to one number: every bit of every velocity, the
/// group of every particle and the counts of every step go into it.
fn fingerprint_of_a_run() -> u64 {
    struct Fnv(u64);

    impl Fnv {
        fn feed(&mut self, bits: u64) {
            for byte in bits.to_le_bytes() {
                self.0 = (self.0 ^ u64::from(byte)).wrapping_mul(0x0000_0100_0000_01b3);
            }
        }
    }

    let models: [&dyn GasModel; 3] = [
        &maxwell(),
        &HardSpheres::new(1.0),
        &VariableHardSpheres::new(1.0, 1.0, 0.74),
    ];
    let mut hash = Fnv(0xcbf2_9ce4_8422_2325);
    for (index, gas) in models.into_iter().enumerate() {
        let mut rng = Rng::new(2024 + index as u64);
        let mut velocities = gas_at_rest(2000, [2.2, 0.4, 0.4], &mut rng);
        let mut series = HDsmc::of_order(3);
        let mut exact = HDsmc::new(Exact::new(8));
        let (mut series_memory, mut exact_memory) = (Carry::default(), Carry::default());
        for _ in 0..5 {
            let time_step = 0.4 / gas.bound(&velocities);
            let report = series
                .collide(
                    cell(&mut velocities),
                    &mut series_memory,
                    time_step,
                    gas,
                    &mut rng,
                )
                .unwrap();
            hash.feed(report.collisions as u64);
            hash.feed(report.dummy_collisions as u64);
            hash.feed(report.evened as u64);
            hash.feed(report.collision_fraction.to_bits());
            for &group in series.groups() {
                hash.feed(u64::from(group));
            }

            let time_step = 0.7 / gas.bound(&velocities);
            let report = exact
                .collide(
                    cell(&mut velocities),
                    &mut exact_memory,
                    time_step,
                    gas,
                    &mut rng,
                )
                .unwrap();
            hash.feed(report.collisions as u64);
            hash.feed(report.dummy_collisions as u64);
            for &group in exact.groups() {
                hash.feed(u64::from(group));
            }
        }
        for velocity in &velocities {
            for component in velocity {
                hash.feed(component.to_bits());
            }
        }
    }

    // Cells of a few particles, whose number changes from step to step:
    // here the numbers are made even, partners are short, and some cells
    // are too small for their collisions.
    let gas = HardSpheres::new(1.0);
    let mut rng = Rng::new(2030);
    let mut velocities = gas_at_rest(40, [1.5, 0.8, 0.8], &mut rng);
    let steps: [(Box<dyn Probabilities>, f64); 5] = [
        (Box::new(Series::new(2)), 1.0),
        (Box::new(Series::new(3)), 1.0),
        (Box::new(Series::new(4)), 0.9),
        (Box::new(Series::new(6)), 1.0),
        (Box::new(Exact::new(12)), 2.4),
    ];
    for (probabilities, part_of_the_longest) in steps {
        // The exact weights have no longest step, and are given their
        // collision fraction.
        let longest = probabilities.longest_step();
        let zeta = if longest.is_finite() {
            part_of_the_longest * longest
        } else {
            part_of_the_longest
        };
        let mut step = HDsmc::new(probabilities);
        let mut memory = Carry::default();
        for _ in 0..300 {
            let particles = 2 + rng.below(39) as usize;
            let velocities = &mut velocities[..particles];
            let time_step = zeta / gas.bound(velocities);
            let report = step
                .collide(cell(velocities), &mut memory, time_step, &gas, &mut rng)
                .unwrap();
            for count in [
                report.collisions,
                report.dummy_collisions,
                report.evened,
                report.left_odd,
                report.kin_paired,
                report.collisions_not_made,
            ] {
                hash.feed(count as u64);
            }
            hash.feed(report.owed_let_go.to_bits());
            for &group in step.groups() {
                hash.feed(u64::from(group));
            }
        }
        for owed in memory.owed() {
            hash.feed(owed.to_bits());
        }
    }
    for velocity in &velocities {
        for component in velocity {
            hash.feed(component.to_bits());
        }
    }
    hash.0
}

#[test]
fn a_seed_gives_the_stored_result_on_every_platform() {
    // This number was stored when the collision step was written. It must
    // come out the same, to the last bit, wherever the checks are run: on
    // another machine, another system, or in a browser. It changes only
    // when the algorithm or the order of its random draws is changed on
    // purpose, and is then to be stored anew.
    assert_eq!(
        fingerprint_of_a_run(),
        STORED_FINGERPRINT,
        "{:#018x}",
        fingerprint_of_a_run()
    );
}

const STORED_FINGERPRINT: u64 = 0x4421_30c1_aae3_b2b9;

/// The mean population of each group over many steps, with its standard
/// error, and the mean number of collisions made in a step.
fn mean_populations(
    order: usize,
    zeta: f64,
    particles: usize,
    steps: usize,
    seed: u64,
) -> (Vec<(f64, f64)>, (f64, f64)) {
    let mut rng = Rng::new(seed);
    let mut velocities = gas_at_rest(particles, [1.0; 3], &mut rng);
    let mut step = HDsmc::of_order(order);
    let mut memory = Carry::default();
    let mut seen: Vec<Vec<f64>> = vec![Vec::new(); order + 1];
    let mut collisions = Vec::new();
    for _ in 0..steps {
        let report = step
            .collide(
                cell(&mut velocities),
                &mut memory,
                zeta,
                &maxwell(),
                &mut rng,
            )
            .unwrap();
        assert_eq!(report.collisions_not_made, 0);
        collisions.push(report.collisions as f64);
        for (group, population) in populations(&step).into_iter().enumerate() {
            seen[group].push(population as f64);
        }
    }
    (
        seen.iter().map(|seen| mean_and_error(seen)).collect(),
        mean_and_error(&collisions),
    )
}

// The two checks below are for the two places where the counts of Eq. (29)
// alone do not give what Section 2.8 of the article asks: the longest step
// of an order, where a group is to be left empty, and a cell of few
// particles, where a round is due less than one collision.

#[test]
fn at_the_longest_step_the_groups_hold_their_shares_and_the_collisions_are_made() {
    let particles = 4321;
    let steps = 2000;
    for order in 2..=6 {
        let series = Series::new(order);
        let zeta = series.longest_step();
        let (populations, collisions) =
            mean_populations(order, zeta, particles, steps, order as u64);
        for (group, ((mean, _), share)) in populations
            .iter()
            .zip(series.shares(zeta))
            .enumerate()
            .skip(1)
        {
            let expected = particles as f64 * share.max(0.0);
            assert!(
                (mean - expected).abs() <= 8.0 / steps as f64 + 1e-9,
                "order {order}, group {group}: {mean} particles, expected {expected}"
            );
        }
        let expected = particles as f64 * zeta / 2.0;
        assert!(
            (collisions.0 - expected).abs() <= 4.0 * collisions.1 + 1e-9,
            "order {order}: {} ± {} collisions, expected {expected}",
            collisions.0,
            collisions.1
        );
    }
}

#[test]
fn in_a_small_cell_the_groups_hold_their_shares_and_the_collisions_are_made() {
    // The order, the collision fraction and the particles of the cell.
    let cells = [
        (2, 0.1, 10),
        (2, 0.5, 4),
        (2, 2.0 / 3.0, 20),
        (3, 0.3, 5),
        (3, 0.4, 20),
        (3, 0.5, 10),
        (3, 0.5, 20),
        (4, 0.3, 50),
        (4, 0.4, 20),
        (5, 1.0 / 3.0, 30),
    ];
    let steps = 200_000;
    for (order, zeta, particles) in cells {
        let series = Series::new(order);
        let (populations, collisions) = mean_populations(order, zeta, particles, steps, 7);
        for (group, ((mean, _), share)) in populations
            .iter()
            .zip(series.shares(zeta))
            .enumerate()
            .skip(1)
        {
            let expected = particles as f64 * share.max(0.0);
            assert!(
                (mean - expected).abs() <= 8.0 / steps as f64 + 1e-9,
                "order {order}, {particles} particles, group {group}: {mean}, expected {expected}"
            );
        }
        let expected = particles as f64 * zeta / 2.0;
        assert!(
            (collisions.0 - expected).abs() <= 4.0 * collisions.1 + 1e-9,
            "order {order}, {particles} particles: {} ± {} collisions, expected {expected}",
            collisions.0,
            collisions.1
        );
    }
}
