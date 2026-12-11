//! The checks on hard spheres and variable hard spheres, Section 8 of the
//! build plan: the collision rate of kinetic theory, the rate at which a
//! stress relaxes, and a gas in equilibrium that is to stay there.

#[path = "../../hdsmc/tests/common/mod.rs"]
mod common;

use baselines::{Bird, Nanbu, Remainder};
use common::{anisotropy, assert_close, fourth_moment, gas_at_rest, mean_and_error, temperatures};
use hdsmc::gas::{GasModel, HardSpheres, MaxwellMolecules, VariableHardSpheres};
use hdsmc::random::Rng;
use hdsmc::step::{Cell, CollisionStep};
use hdsmc::vector::Vector;
use std::f64::consts::PI;

/// A baseline: a collision step that keeps the part of a pair left over.
trait Baseline: CollisionStep<Memory = Remainder> + Clone {}
impl<S: CollisionStep<Memory = Remainder> + Clone> Baseline for S {}

/// What a run of steps did, added up.
#[derive(Default)]
struct Run {
    time: f64,
    collisions: usize,
    dummy_collisions: usize,
    above_the_bound: usize,
}

/// Takes steps of the given collision fraction in a cell of unit number
/// density until `time` has passed. The time step of each is set from the
/// bound of the gas as the step finds it.
fn run<S: Baseline, G: GasModel + ?Sized>(
    step: &S,
    velocities: &mut [Vector],
    gas: &G,
    zeta: f64,
    time: f64,
    rng: &mut Rng,
) -> Run {
    let mut step = step.clone();
    let mut memory = Remainder::default();
    let volume = velocities.len() as f64;
    let mut run = Run::default();
    while run.time < time {
        let time_step = (zeta / gas.bound(velocities)).min(time - run.time);
        let report = step
            .collide(
                Cell::new(velocities, volume, 1.0),
                &mut memory,
                time_step,
                gas,
                rng,
            )
            .unwrap();
        run.time += time_step;
        run.collisions += report.collisions;
        run.dummy_collisions += report.dummy_collisions;
        run.above_the_bound += report.above_the_bound;
    }
    run
}

#[test]
fn hard_spheres_in_equilibrium_collide_at_the_rate_of_kinetic_theory() {
    // A particle of a gas in equilibrium collides at the rate √2 n σ_T c̄,
    // with c̄ = √(8T/π) the mean speed. Here n, σ_T and T are all one.
    fn check<S: Baseline>(name: &str, step: &S, zeta: f64) {
        let expected = 2.0_f64.sqrt() * (8.0 / PI).sqrt();
        let particles = 20_000;
        let gas = HardSpheres::new(1.0);
        let mut rng = Rng::new(100 + (10.0 * zeta) as u64);
        let mut velocities = gas_at_rest(particles, [1.0; 3], &mut rng);
        let run = run(step, &mut velocities, &gas, zeta, 6.0, &mut rng);

        // Two particles collide in every collision that is not a dummy.
        let collided = run.collisions - run.dummy_collisions;
        let rate = 2.0 * collided as f64 / (particles as f64 * run.time);
        eprintln!(
            "{name}, ζ = {zeta}: rate {rate:.4}, expected {expected:.4}; {:.1}% dummies, {} of {} above the bound",
            100.0 * run.dummy_collisions as f64 / run.collisions as f64,
            run.above_the_bound,
            run.collisions
        );
        assert_close(rate / expected, 1.0, 4.0 / (collided as f64).sqrt());
        assert!(run.dummy_collisions > 0);
        // A pair above the bound is rare.
        assert!(run.above_the_bound as f64 <= 1e-4 * run.collisions as f64);
    }
    check("Nanbu", &Nanbu::new(), 0.3);
    check("Nanbu", &Nanbu::new(), 1.0);
    check("Bird", &Bird::new(), 0.3);
    check("Bird", &Bird::new(), 2.0);
}

#[test]
fn a_gas_in_equilibrium_stays_as_it_is() {
    fn check<S: Baseline>(scheme: &str, step: &S, zeta: f64) {
        let models: [(&str, &dyn GasModel); 2] = [
            ("hard spheres", &HardSpheres::new(1.0)),
            (
                "variable hard spheres",
                &VariableHardSpheres::new(1.0, 1.0, 0.74),
            ),
        ];
        for (name, gas) in models {
            let mut rng = Rng::new(200);
            let mut velocities = gas_at_rest(1_000_000, [1.0; 3], &mut rng);
            let steps = (6.0 / zeta).ceil() as usize;
            let mut step = step.clone();
            let mut memory = Remainder::default();
            for _ in 0..steps {
                let time_step = zeta / gas.bound(&velocities);
                step.collide(
                    Cell::new(&mut velocities, 1e6, 1.0),
                    &mut memory,
                    time_step,
                    gas,
                    &mut rng,
                )
                .unwrap();
            }

            // The scatter of each moment over a million particles.
            let [x, y, z] = temperatures(&velocities);
            eprintln!(
                "{scheme}, {name}, {steps} steps of {zeta}: T = {x:.4}, {y:.4}, {z:.4}, fourth moment {:.4}",
                fourth_moment(&velocities)
            );
            assert_close(anisotropy(&velocities), 0.0, 4.0 * (3.0_f64 / 1e6).sqrt());
            assert_close(
                fourth_moment(&velocities),
                15.0,
                4.0 * (720.0_f64 / 1e6).sqrt(),
            );
        }
    }
    check("Nanbu", &Nanbu::new(), 0.3);
    check("Bird", &Bird::new(), 0.3);
    check("Bird", &Bird::new(), 2.0);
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
    // domain, and is one that the cell can take whatever becomes of its
    // velocities: the bound of the relative speed that the gas models use
    // is never above the square root of `6 Σ v²`, and the collisions keep
    // `Σ v²`.
    fn check<S: Baseline>(scheme: &str, step: &S, zeta: f64) {
        let models: [(&str, &dyn GasModel); 3] = [
            ("Maxwell molecules", &MaxwellMolecules::new(1.0)),
            ("hard spheres", &HardSpheres::new(1.0)),
            (
                "variable hard spheres",
                &VariableHardSpheres::new(1.0, 1.0, 0.74),
            ),
        ];
        for (name, gas) in models {
            let mut rng = Rng::new(300);
            let mut step = step.clone();
            let cells = 40_000;
            let (mut second, mut fourth_along, mut fourth) = (Vec::new(), Vec::new(), Vec::new());
            let mut collided = 0;
            for _ in 0..cells {
                let mut velocities: Vec<Vector> = (0..20)
                    .map(|_| [rng.normal(), rng.normal(), rng.normal()])
                    .collect();
                let energy: f64 = velocities.iter().flatten().map(|c| c * c).sum();
                let fastest_pair = (6.0 * energy).sqrt();
                let time_step = zeta / gas.collision_rate(fastest_pair);
                let mut memory = Remainder::default();
                for _ in 0..30 {
                    let report = step
                        .collide(
                            Cell::new(&mut velocities, 20.0, 1.0),
                            &mut memory,
                            time_step,
                            gas,
                            &mut rng,
                        )
                        .unwrap();
                    collided += report.collisions - report.dummy_collisions;
                }
                let mean =
                    |of: &dyn Fn(&Vector) -> f64| velocities.iter().map(of).sum::<f64>() / 20.0;
                // Along x, against the mean of the other two.
                second.push(mean(&|v| v[0] * v[0] - 0.5 * (v[1] * v[1] + v[2] * v[2])));
                fourth_along.push(mean(&|v| v[0].powi(4)));
                fourth.push(mean(&|v| (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).powi(2)));
            }
            eprintln!(
                "{scheme}, {name}: {:.1} collisions for each particle",
                2.0 * collided as f64 / (20.0 * cells as f64)
            );
            assert!(collided > 20 * cells);
            for (what, samples, expected) in [
                ("the anisotropy", &second, 0.0),
                ("⟨v_x⁴⟩", &fourth_along, 3.0),
                ("⟨v⁴⟩", &fourth, 15.0),
            ] {
                let (mean, error) = mean_and_error(samples);
                assert!(
                    (mean - expected).abs() <= 4.0 * error,
                    "{scheme}, {name}: {what} is {mean} ± {error}, expected {expected}"
                );
            }
        }
    }
    check("Nanbu", &Nanbu::new(), 1.0);
    check("Bird", &Bird::new(), 1.0);
    check("Bird", &Bird::new(), 4.0);
}

#[test]
fn the_stress_of_hard_spheres_relaxes_at_the_rate_of_their_viscosity() {
    // A small anisotropy of the stress decays at the rate p / μ. For hard
    // spheres the viscosity is μ = (5 / 16) √(π m k T) / σ_T to the first
    // approximation of Chapman and Enskog, which gives the rate
    // (16 / 5√π) n σ_T √(kT / m): 1.8054 with n, σ_T, T and m all one.
    fn check<S: Baseline>(name: &str, step: &S, seed: u64) {
        let rate = 16.0 / (5.0 * PI.sqrt());
        let time = 0.1;
        let gas = HardSpheres::new(1.0);
        let left: Vec<f64> = (0..16)
            .map(|run_of| {
                let mut rng = Rng::new(seed + run_of);
                let mut velocities = gas_at_rest(2_000_000, [1.1, 0.95, 0.95], &mut rng);
                let before = anisotropy(&velocities);
                run(step, &mut velocities, &gas, 0.1, time, &mut rng);
                anisotropy(&velocities) / before
            })
            .collect();
        let (mean, error) = mean_and_error(&left);
        let expected = (-rate * time).exp();
        eprintln!("{name}: anisotropy left {mean:.5} ± {error:.5}, expected {expected:.5}");
        // The rate is that of a small anisotropy at the start of its decay,
        // and it rises with the anisotropy (by 1% at twice the one here),
        // so the check allows 0.002 besides the scatter. It tells the rate
        // to about 4%: an acceptance test that took no account of the
        // relative speed would be out by tens of percent. The check of the
        // collision rate in equilibrium, above, is the finer of the two.
        assert!((mean - expected).abs() <= 4.0 * error + 2e-3);
        assert!(error <= 2e-3);
    }
    check("Nanbu", &Nanbu::new(), 400);
    check("Bird", &Bird::new(), 500);
}
