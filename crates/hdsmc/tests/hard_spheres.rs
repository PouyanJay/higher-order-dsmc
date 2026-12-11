//! The checks on the collision models whose rate depends on the relative
//! speed: the bound, the acceptance test and the dummy collisions.

mod common;

use common::{anisotropy, assert_close, fourth_moment, gas_at_rest, mean_and_error, temperatures};
use hdsmc::gas::{GasModel, HardSpheres, VariableHardSpheres};
use hdsmc::random::Rng;
use hdsmc::step::{Cell, CollisionStep, Report};
use hdsmc::vector::Vector;
use hdsmc::{Carry, HDsmc};
use std::f64::consts::PI;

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
fn run<G: GasModel>(
    velocities: &mut [Vector],
    gas: &G,
    order: usize,
    zeta: f64,
    time: f64,
    rng: &mut Rng,
) -> Run {
    let mut step = HDsmc::of_order(order);
    let mut memory = Carry::default();
    let volume = velocities.len() as f64;
    let mut run = Run::default();
    while run.time < time {
        let time_step = (zeta / gas.bound(velocities)).min(time - run.time);
        let report: Report = step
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
    let expected = 2.0_f64.sqrt() * (8.0 / PI).sqrt();
    let particles = 20_000;
    let gas = HardSpheres::new(1.0);

    for order in 1..=4 {
        let mut rng = Rng::new(100 + order as u64);
        let mut velocities = gas_at_rest(particles, [1.0; 3], &mut rng);
        let run = run(&mut velocities, &gas, order, 0.3, 6.0, &mut rng);

        // Two particles collide in every collision that is not a dummy.
        let collided = run.collisions - run.dummy_collisions;
        let rate = 2.0 * collided as f64 / (particles as f64 * run.time);
        eprintln!(
            "order {order}: rate {rate:.4}, expected {expected:.4}; {:.1}% dummies, {} of {} above the bound",
            100.0 * run.dummy_collisions as f64 / run.collisions as f64,
            run.above_the_bound,
            run.collisions
        );
        assert_close(rate / expected, 1.0, 4.0 / (collided as f64).sqrt());
        assert!(run.dummy_collisions > 0);
        // A pair above the bound is rare.
        assert!(run.above_the_bound as f64 <= 1e-4 * run.collisions as f64);
    }
}

#[test]
fn a_gas_in_equilibrium_stays_as_it_is() {
    let models: [(&str, &dyn GasModel); 2] = [
        ("hard spheres", &HardSpheres::new(1.0)),
        (
            "variable hard spheres",
            &VariableHardSpheres::new(1.0, 1.0, 0.74),
        ),
    ];
    for (name, gas) in models {
        for order in 1..=3 {
            let mut rng = Rng::new(200 + order as u64);
            let mut velocities = gas_at_rest(1_000_000, [1.0; 3], &mut rng);
            let mut step = HDsmc::of_order(order);
            let mut memory = Carry::default();
            for _ in 0..20 {
                let time_step = 0.3 / gas.bound(&velocities);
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
                "{name}, order {order}: T = {x:.4}, {y:.4}, {z:.4}, fourth moment {:.4}",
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
}

#[test]
fn the_stress_of_hard_spheres_relaxes_at_the_rate_of_their_viscosity() {
    // A small anisotropy of the stress decays at the rate p / μ. For hard
    // spheres the viscosity is μ = (5 / 16) √(π m k T) / σ_T to the first
    // approximation of Chapman and Enskog, which gives the rate
    // (16 / 5√π) n σ_T √(kT / m): 1.8054 with n, σ_T, T and m all one.
    let rate = 16.0 / (5.0 * PI.sqrt());
    let time = 0.1;
    let gas = HardSpheres::new(1.0);

    for order in [1, 2, 3] {
        let left: Vec<f64> = (0..16)
            .map(|seed| {
                let mut rng = Rng::new(300 * order as u64 + seed);
                let mut velocities = gas_at_rest(2_000_000, [1.1, 0.95, 0.95], &mut rng);
                let before = anisotropy(&velocities);
                run(&mut velocities, &gas, order, 0.1, time, &mut rng);
                anisotropy(&velocities) / before
            })
            .collect();
        let (mean, error) = mean_and_error(&left);
        let expected = (-rate * time).exp();
        eprintln!("order {order}: anisotropy left {mean:.5} ± {error:.5}, expected {expected:.5}");
        // The rate is that of a small anisotropy at the start of its decay,
        // and it rises with the anisotropy (by 1% at twice the one here),
        // so the check allows 0.002 besides the scatter. It tells the rate
        // to about 4%: an acceptance test that took no account of the
        // relative speed would be out by tens of percent. The check of the
        // collision rate in equilibrium, above, is the finer of the two.
        assert!((mean - expected).abs() <= 4.0 * error + 2e-3);
        assert!(error <= 2e-3);
    }
}
