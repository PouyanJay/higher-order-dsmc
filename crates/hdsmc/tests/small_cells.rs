//! The checks on cells of few particles, and on the longest step of an
//! order: the two places where the counts of Eq. (29) alone do not leave the
//! groups with their shares, and where the step does what the opening of
//! `rounds.rs` describes to mend that.
//!
//! The yardstick is again one cell of Maxwell molecules, Section 2.9 of the
//! article: one step of the order `m` leaves `Σ a_j(ζ) C(2j, j) / 4^j` of
//! the anisotropy, whatever the number of particles.

mod common;

use common::{assert_close, assert_measured, energy, mean_and_error, momentum};
use hdsmc::gas::{GasModel, HardSpheres, MaxwellMolecules, VariableHardSpheres};
use hdsmc::probabilities::{Probabilities, Series};
use hdsmc::random::Rng;
use hdsmc::step::{Cell, CollisionStep};
use hdsmc::vector::Vector;
use hdsmc::{Carry, HDsmc};

/// A cell of unit number density.
fn cell(velocities: &mut [Vector]) -> Cell<'_> {
    let volume = velocities.len() as f64;
    Cell::new(velocities, volume, 1.0)
}

/// The share of the anisotropy that one step of the order leaves, by the
/// shares of its groups, Eqs. (31) and (32).
fn anisotropy_left(order: usize, zeta: f64) -> f64 {
    let mut of_group = 1.0;
    let mut left = 0.0;
    for (j, share) in Series::new(order).shares(zeta).iter().enumerate() {
        if j > 0 {
            of_group *= (2 * j - 1) as f64 / (2 * j) as f64;
        }
        left += share * of_group;
    }
    left
}

/// What was measured of one step in a small cell.
struct Measured {
    /// The share of the anisotropy that the step left, batch by batch.
    left: Vec<f64>,
    /// The collisions of a step, as a share of `N ζ / 2`.
    collisions: f64,
    /// What the reports counted, in all: partners that had met, odd numbers
    /// left odd, collisions not made, and particles owed that were let go.
    kin_paired: usize,
    left_odd: usize,
    collisions_not_made: usize,
    owed_let_go: f64,
}

/// Measures one step in a cell of the given number of particles, over many
/// steps, in batches.
///
/// Before each step every particle is given the velocity `(±1, 0, 0)`, the
/// sign at random, so that the anisotropy `v_x² - (v_y² + v_z²) / 2` of a
/// particle is 1 before the step with no scatter at all, and the mean of it
/// over the particles after the step is the share that is left.
///
/// The cell either keeps its memory from step to step, as a cell of a
/// domain does, or is a new cell at every step, as every cell is at the
/// first step of a run.
fn measure(order: usize, zeta: f64, particles: usize, new_cell_each_step: bool) -> Measured {
    let gas = MaxwellMolecules::new(1.0);
    let mut rng = Rng::new((1000 * order + particles) as u64 + u64::from(new_cell_each_step));
    let mut step = HDsmc::of_order(order);
    let mut memory = Carry::default();
    let mut velocities = vec![[0.0; 3]; particles];

    let batches = 20;
    let steps = 200_000_000 / particles / batches;
    let (mut collisions, mut kin_paired, mut left_odd, mut collisions_not_made) = (0, 0, 0, 0);
    let mut owed_let_go = 0.0;
    let left = (0..batches)
        .map(|_| {
            let mut left = 0.0;
            for _ in 0..steps {
                let mut bits = 0;
                for (at, velocity) in velocities.iter_mut().enumerate() {
                    if at % 64 == 0 {
                        bits = rng.next_u64();
                    }
                    *velocity = [if bits & 1 == 1 { 1.0 } else { -1.0 }, 0.0, 0.0];
                    bits >>= 1;
                }
                if new_cell_each_step {
                    memory = Carry::default();
                }
                let report = step
                    .collide(cell(&mut velocities), &mut memory, zeta, &gas, &mut rng)
                    .unwrap();
                collisions += report.collisions;
                kin_paired += report.kin_paired;
                left_odd += report.left_odd;
                collisions_not_made += report.collisions_not_made;
                owed_let_go += report.owed_let_go;
                for v in &velocities {
                    left += v[0] * v[0] - 0.5 * (v[1] * v[1] + v[2] * v[2]);
                }
            }
            left / (steps * particles) as f64
        })
        .collect();
    Measured {
        left,
        collisions: collisions as f64 / (batches * steps) as f64 / (particles as f64 * zeta / 2.0),
        kin_paired,
        left_odd,
        collisions_not_made,
        owed_let_go,
    }
}

/// One step in a small cell leaves what the order predicts, to a few parts
/// in a hundred thousand, in a cell that keeps its memory and in a new one:
/// well within the error that the order itself has left, where it has any
/// to speak of. The cell is large enough for its order: nothing of what a
/// cell too small is known by is counted.
#[track_caller]
fn check_one_step(order: usize, zeta: f64, particles: usize) {
    for new_cell_each_step in [false, true] {
        let measured = measure(order, zeta, particles, new_cell_each_step);
        let (mean, error) = mean_and_error(&measured.left);
        eprintln!(
            "order {order}, ζ = {zeta:.4}, {particles} particles, {}: {mean:.6} ± {error:.6} left, \
             predicted {:.6}",
            if new_cell_each_step {
                "a new cell"
            } else {
                "a cell kept"
            },
            anisotropy_left(order, zeta)
        );
        assert_measured(&measured.left, anisotropy_left(order, zeta), 7e-5);
        assert_close(measured.collisions, 1.0, 5e-4);
        assert_eq!(measured.kin_paired, 0);
        assert_eq!(measured.left_odd, 0);
        assert_eq!(measured.collisions_not_made, 0);
        assert_eq!(measured.owed_let_go, 0.0);
    }
}

#[test]
fn second_order_in_10_particles_at_a_short_step() {
    // A round of less than a collision in twenty steps.
    check_one_step(2, 0.1, 10);
}

#[test]
fn second_order_in_4_particles_at_its_longest_step() {
    // The fewest that the second order has room in: a collision of each
    // round and one more of the second take four.
    check_one_step(2, 2.0 / 3.0, 4);
}

#[test]
fn second_order_in_6_particles_at_its_longest_step() {
    check_one_step(2, 2.0 / 3.0, 6);
}

#[test]
fn second_order_in_20_particles_at_its_longest_step() {
    // Group 1 is to be left empty.
    check_one_step(2, 2.0 / 3.0, 20);
}

#[test]
fn third_order_in_8_particles_at_its_longest_step() {
    // The fewest that the third order has room in.
    check_one_step(3, 0.5, 8);
}

#[test]
fn third_order_in_20_particles_at_its_longest_step() {
    // Group 2 is to be left empty: the case of every comparison of the
    // third order with the others.
    check_one_step(3, 0.5, 20);
}

#[test]
fn third_order_in_100_particles_at_its_longest_step() {
    check_one_step(3, 0.5, 100);
}

#[test]
fn third_order_in_20_particles_inside_its_longest_step() {
    // Here particles that have met, were they paired again, would cost
    // nine parts in ten thousand.
    check_one_step(3, 0.4, 20);
}

#[test]
fn third_order_in_50_particles_just_inside_its_longest_step() {
    // Group 2 is to be left with a quarter of a particle.
    check_one_step(3, 0.49, 50);
}

#[test]
fn fourth_order_in_100_particles_at_its_longest_step() {
    check_one_step(4, 0.4, 100);
}

#[test]
fn fifth_order_in_300_particles_at_its_longest_step() {
    check_one_step(5, 1.0 / 3.0, 300);
}

#[test]
fn a_cell_too_small_for_its_order_is_known_by_its_reports() {
    // Fourth order in 10 particles at its longest step. The upper groups
    // hold less than a particle between them, the step cannot be made as it
    // is meant, and it says so: partners that have met are paired, and odd
    // numbers are left odd. The step is out by more than its order allows,
    // though by far less than the 2.5% that the fourth order is out
    // without the mending.
    let measured = measure(4, 0.4, 10, false);
    assert!(measured.kin_paired > 0);
    assert!(measured.left_odd > 0);
    let (mean, _) = mean_and_error(&measured.left);
    assert!((mean - anisotropy_left(4, 0.4)).abs() < 1e-3);

    // Third order in 4 particles: what a group is owed is more than a cell
    // carries, too.
    let measured = measure(3, 0.5, 4, false);
    assert!(measured.kin_paired > 0);
    assert!(measured.left_odd > 0);
    assert!(measured.owed_let_go > 0.0);

    // Second order at its longest step is to leave group 1 empty, and in 3
    // particles it cannot: a collision of each round takes all three, and
    // leaves one of them in group 1. The cell says so, in a cell kept and
    // in a new one, and makes its collisions all the same, to within a
    // third of their number.
    for new_cell_each_step in [false, true] {
        let measured = measure(2, 2.0 / 3.0, 3, new_cell_each_step);
        assert!(measured.left_odd > 0);
        assert_eq!(measured.owed_let_go > 0.0, !new_cell_each_step);
        assert!((measured.collisions - 1.0).abs() < 0.35);
        let (mean, _) = mean_and_error(&measured.left);
        assert!((mean - anisotropy_left(2, 2.0 / 3.0)).abs() < 0.12);
    }

    // In 2 particles the second round can make no collision, and the cell
    // counts the ones that it does not make.
    for new_cell_each_step in [false, true] {
        let measured = measure(2, 1.0 / 3.0, 2, new_cell_each_step);
        assert!(measured.collisions_not_made > 0);
        assert_eq!(measured.left_odd, 0);
    }
}

#[test]
fn hard_spheres_and_variable_hard_spheres_keep_the_shares_in_a_small_cell() {
    // The bound is taken from the particles, so the collision fraction is
    // another at every step, and most pairs are turned down. The groups and
    // the pairs are counted as for any gas.
    let models: [(&str, &dyn GasModel); 2] = [
        ("hard spheres", &HardSpheres::new(1.0)),
        (
            "variable hard spheres",
            &VariableHardSpheres::new(1.0, 1.0, 0.74),
        ),
    ];
    for (name, gas) in models {
        for (order, part_of_the_longest) in [(2, 1.0), (3, 1.0), (3, 0.6), (4, 0.9)] {
            let series = Series::new(order);
            let mut rng = Rng::new(50 + order as u64);
            let mut velocities: Vec<Vector> = (0..30)
                .map(|_| [rng.normal(), rng.normal(), rng.normal()])
                .collect();
            let (momentum_before, energy_before) = (momentum(&velocities), energy(&velocities));

            let mut step = HDsmc::of_order(order);
            let mut memory = Carry::default();
            let steps = 20_000;
            let mut held = vec![0.0; order + 1];
            let mut due = vec![0.0; order + 1];
            let (mut more_pairs, mut dummies) = (Vec::new(), 0);
            for _ in 0..steps {
                let time_step =
                    part_of_the_longest * series.longest_step() / gas.bound(&velocities);
                let report = step
                    .collide(cell(&mut velocities), &mut memory, time_step, gas, &mut rng)
                    .unwrap();
                assert_eq!(report.collisions_not_made, 0);
                let zeta = report.collision_fraction;
                let shares = series.shares(zeta);
                for &group in step.groups() {
                    held[usize::from(group)] += 1.0;
                }
                for group in 0..=order {
                    due[group] += 30.0 * shares[group].max(0.0);
                }
                more_pairs.push(report.collisions as f64 - 15.0 * zeta);
                dummies += report.dummy_collisions;
            }

            for group in 1..=order {
                assert!(
                    (held[group] - due[group]).abs() <= 8.0 + 1e-6,
                    "{name}, order {order}, group {group}: {} particles held, {} due",
                    held[group],
                    due[group]
                );
            }
            let (mean, error) = mean_and_error(&more_pairs);
            assert!(
                mean.abs() <= 4.0 * error,
                "{name}, order {order}: {mean} ± {error} pairs a step more than N ζ / 2"
            );
            assert!(dummies > 0);

            let momentum_after = momentum(&velocities);
            for axis in 0..3 {
                assert_close(momentum_after[axis], momentum_before[axis], 1e-9);
            }
            assert_close(energy(&velocities) / energy_before, 1.0, 1e-10);
        }
    }
}

#[test]
fn a_gas_in_equilibrium_stays_in_equilibrium_in_small_cells() {
    // Many cells of 20 particles, each drawn from a gas at rest at unit
    // temperature, and each taken through many steps. A collision keeps the
    // momentum and the energy of its cell, and nothing else of the gas is to
    // change: over the cells the velocities stay those of the gas they were
    // drawn from, with `⟨v_x²⟩ = 1`, `⟨v_x⁴⟩ = 3` and `⟨v⁴⟩ = 15`.
    //
    // The time step of a cell is the same at every step, as it is in a
    // domain, and is the longest that the cell can take whatever becomes of
    // its velocities: the bound of the relative speed that the gas models
    // use is never above the square root of `6 Σ v²`, and the collisions
    // keep `Σ v²`. For Maxwell molecules, whose bound is the same for any
    // velocities, every step is then the longest step of the order.
    let models: [(&str, &dyn GasModel); 3] = [
        ("Maxwell molecules", &MaxwellMolecules::new(1.0)),
        ("hard spheres", &HardSpheres::new(1.0)),
        (
            "variable hard spheres",
            &VariableHardSpheres::new(1.0, 1.0, 0.74),
        ),
    ];
    for (name, gas) in models {
        for order in [2, 3, 4] {
            let longest = Series::new(order).longest_step();
            let mut rng = Rng::new(60 + order as u64);
            let mut step = HDsmc::of_order(order);
            let cells = 40_000;
            let (mut second, mut fourth_along, mut fourth) = (Vec::new(), Vec::new(), Vec::new());
            let mut collision_fractions = Vec::new();
            for _ in 0..cells {
                let mut velocities: Vec<Vector> = (0..20)
                    .map(|_| [rng.normal(), rng.normal(), rng.normal()])
                    .collect();
                let fastest_pair = (6.0 * energy(&velocities)).sqrt();
                let time_step = longest / gas.collision_rate(fastest_pair);
                let mut memory = Carry::default();
                for _ in 0..30 {
                    let report = step
                        .collide(cell(&mut velocities), &mut memory, time_step, gas, &mut rng)
                        .unwrap();
                    collision_fractions.push(report.collision_fraction / longest);
                }
                let mean =
                    |of: &dyn Fn(&Vector) -> f64| velocities.iter().map(of).sum::<f64>() / 20.0;
                // Along x, against the mean of the other two.
                second.push(mean(&|v| v[0] * v[0] - 0.5 * (v[1] * v[1] + v[2] * v[2])));
                fourth_along.push(mean(&|v| v[0].powi(4)));
                fourth.push(mean(&|v| (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).powi(2)));
            }
            eprintln!(
                "{name}, order {order}: the steps are {:.2} of the longest on average",
                mean_and_error(&collision_fractions).0
            );
            for (what, samples, expected) in [
                ("the anisotropy", &second, 0.0),
                ("⟨v_x⁴⟩", &fourth_along, 3.0),
                ("⟨v⁴⟩", &fourth, 15.0),
            ] {
                let (mean, error) = mean_and_error(samples);
                assert!(
                    (mean - expected).abs() <= 4.0 * error,
                    "{name}, order {order}: {what} is {mean} ± {error}, expected {expected}"
                );
            }
        }
    }
}
