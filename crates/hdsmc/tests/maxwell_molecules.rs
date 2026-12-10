//! The checks on one cell of Maxwell molecules, Section 8 of the build plan
//! and Section 2.9 of the article: the collision equation is solved exactly
//! there, and the method must follow it to its order.
//!
//! Time is counted in mean collision times: the collision rate and the
//! number density are both one, so that the collision fraction is the time
//! step itself.

mod common;

use common::{
    anisotropy, assert_close, assert_measured, assert_ruled_out, fourth_moment, gas_at_rest,
    heat_flux, mean_and_error, mean_of, series_of_the_exponential,
};
use hdsmc::gas::MaxwellMolecules;
use hdsmc::probabilities::{Exact, Probabilities, Series};
use hdsmc::random::Rng;
use hdsmc::step::{Cell, CollisionStep};
use hdsmc::vector::{Vector, scale};
use hdsmc::{Carry, HDsmc};

/// Takes `steps` steps of the given order and collision fraction.
fn relax(velocities: &mut [Vector], order: usize, zeta: f64, steps: usize, rng: &mut Rng) {
    let gas = MaxwellMolecules::new(1.0);
    let mut step = HDsmc::of_order(order);
    let mut memory = Carry::default();
    let volume = velocities.len() as f64;
    for _ in 0..steps {
        step.collide(
            Cell::new(velocities, volume, 1.0),
            &mut memory,
            zeta,
            &gas,
            rng,
        )
        .unwrap();
    }
}

/// `C(2j, j) / 4^j`, the anisotropy of the group `f_j` as a share of that
/// of `f_0`, Eq. (31).
fn anisotropy_of_group(j: usize) -> f64 {
    (1..=j)
        .map(|i| (2 * i - 1) as f64 / (2 * i) as f64)
        .product()
}

/// The share of the anisotropy that one step of the method of order `m`
/// leaves, by the shares of its groups: the left side of Eq. (32),
/// `Σ a_j(ζ) C(2j, j) / 4^j`.
fn anisotropy_left(order: usize, zeta: f64) -> f64 {
    Series::new(order)
        .shares(zeta)
        .iter()
        .enumerate()
        .map(|(j, share)| share * anisotropy_of_group(j))
        .sum()
}

/// The steps that an order needs to follow the anisotropy over one mean
/// collision time to within `tolerance`, as a share of it: as many as the
/// accuracy asks for, and never fewer than the order can sample.
fn steps_needed(order: usize, tolerance: f64) -> usize {
    let exact = (-0.5_f64).exp();
    let fewest = (order + 1).div_ceil(2);
    (fewest..)
        .find(|&steps| {
            let left = anisotropy_left(order, 1.0 / steps as f64).powi(steps as i32);
            (left - exact).abs() / exact <= tolerance
        })
        .unwrap()
}

/// A gas at rest with a heat flux along x: two streams of equal weight
/// that move against each other, one colder than the other.
fn gas_with_a_heat_flux(particles: usize, rng: &mut Rng) -> Vec<Vector> {
    let mut velocities = gas_at_rest(particles / 2, [0.5; 3], rng);
    velocities.extend(gas_at_rest(particles - particles / 2, [1.5; 3], rng));
    for (i, velocity) in velocities.iter_mut().enumerate() {
        velocity[0] += if i < particles / 2 { 1.0 } else { -1.0 };
    }
    velocities
}

/// A gas distributed as the BKW solution at the parameter `k`,
///
/// `f = e^{-v²/2K} / (2πK)^{3/2} [(5K - 3) / 2K + (1 - K) / 2K² v²]`
///
/// which is a mixture: a share `(5K - 3) / 2K` of a Maxwellian of
/// temperature `K`, and the rest of the density `v² e^{-v²/2K}`, whose speed
/// is the length of five normal numbers of variance `K`.
fn bkw_gas(particles: usize, k: f64, rng: &mut Rng) -> Vec<Vector> {
    let share_of_the_maxwellian = (5.0 * k - 3.0) / (2.0 * k);
    assert!(share_of_the_maxwellian >= 0.0);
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
                let squares: f64 = (0..5).map(|_| rng.normal().powi(2)).sum();
                scale(rng.direction(), width * squares.sqrt())
            }
        })
        .collect()
}

#[test]
fn eq_32_the_shares_leave_the_series_of_the_exponential_of_the_anisotropy() {
    for order in 1..=8 {
        for zeta in [0.0, 0.05, 0.1, 0.3, 0.5, 0.8, 1.2] {
            assert_close(
                anisotropy_left(order, zeta),
                series_of_the_exponential(-zeta / 2.0, order),
                1e-12,
            );
        }
    }
}

#[test]
fn the_error_of_one_step_at_a_collision_fraction_of_0_3() {
    // The build plan, and Fig. 7 of the article: 1.2%, 6.3e-4, 2.4e-5,
    // 7.2e-7 and 1.8e-8 for the orders 1 to 5.
    let exact = (-0.15_f64).exp();
    let errors: Vec<String> = (1..=5)
        .map(|order| {
            format!(
                "{:.1e}",
                (anisotropy_left(order, 0.3) - exact).abs() / exact
            )
        })
        .collect();
    assert_eq!(errors, ["1.2e-2", "6.3e-4", "2.4e-5", "7.2e-7", "1.8e-8"]);
}

#[test]
fn the_steps_that_each_order_needs_over_one_mean_collision_time() {
    // To within 0.1%: the build plan.
    let needed: Vec<usize> = (1..=5).map(|order| steps_needed(order, 1e-3)).collect();
    assert_eq!(needed, [126, 5, 2, 3, 3]);

    // To within 1% and 0.01%: Section 2.10 of the article.
    assert_eq!(steps_needed(1, 1e-2), 13);
    assert_eq!(steps_needed(2, 1e-2), 2);
    assert_eq!(steps_needed(1, 1e-4), 1251);
    assert_eq!(steps_needed(4, 1e-4), 3);
}

#[test]
fn one_step_leaves_the_anisotropy_that_its_order_predicts() {
    // The order, the collision fraction, and the orders whose prediction the
    // measurement must rule out. At a collision fraction of 0.3 the third
    // order and those above it predict the same to within 2e-5, which no
    // run of this size can resolve: there the check is only that the
    // measurement agrees, and it is the groups, checked one by one below,
    // that tell those orders apart.
    let cases: [(usize, f64, &[usize]); 10] = [
        (1, 0.3, &[2]),
        (2, 0.3, &[1]),
        (3, 0.3, &[1]),
        (4, 0.3, &[1]),
        (5, 0.3, &[1]),
        (1, 0.5, &[2]),
        (2, 0.5, &[1, 3]),
        (3, 0.5, &[1, 2]),
        (1, 1.0, &[2]),
        (2, 2.0 / 3.0, &[1, 3]),
    ];
    for (order, zeta, others) in cases {
        let left: Vec<f64> = (0..24)
            .map(|run| {
                let mut rng = Rng::new(1000 * order as u64 + run);
                let mut velocities = gas_at_rest(400_000, [2.2, 0.4, 0.4], &mut rng);
                let before = anisotropy(&velocities);
                relax(&mut velocities, order, zeta, 1, &mut rng);
                anisotropy(&velocities) / before
            })
            .collect();
        let (mean, error) = mean_and_error(&left);
        eprintln!(
            "order {order}, ζ = {zeta:.3}: measured {mean:.6} ± {error:.6}, predicted {:.6}, exact {:.6}",
            anisotropy_left(order, zeta),
            (-zeta / 2.0).exp()
        );
        assert_measured(&left, anisotropy_left(order, zeta), 5e-4);
        for &other in others {
            // The polynomial of another order, at this collision fraction.
            assert_ruled_out(&left, series_of_the_exponential(-zeta / 2.0, other));
        }
    }
}

#[test]
fn a_dummy_collision_counts_as_a_collision_and_changes_nothing() {
    // A margin of 2 on the bound of Maxwell molecules turns half of the
    // pairs down. A pair that is turned down keeps its anisotropy, and one
    // that collides passes on a quarter of it for each partner, Eq. (30),
    // so that a collision of the doubled count passes on 3/4 where one of
    // the true count passes on 1/2. The groups then leave the series of
    // e^{-ζ/4} in the doubled collision fraction ζ, which is the series of
    // Eq. (32) at the true one: the dummies cost collisions and no accuracy.
    let gas = MaxwellMolecules::new(1.0);
    // The order, the time step in true mean collision times, and the
    // orders to rule out.
    let cases: [(usize, f64, &[usize]); 3] = [(1, 0.4, &[2]), (2, 0.3, &[1]), (3, 0.25, &[1])];
    for (order, time_step, others) in cases {
        let mut dummies = 0;
        let mut collisions = 0;
        let left: Vec<f64> = (0..24)
            .map(|run| {
                let mut rng = Rng::new(8000 * order as u64 + run);
                let mut velocities = gas_at_rest(400_000, [2.2, 0.4, 0.4], &mut rng);
                let before = anisotropy(&velocities);
                let report = HDsmc::of_order(order)
                    .with_bound_margin(2.0)
                    .collide(
                        Cell::new(&mut velocities, 4e5, 1.0),
                        &mut Carry::default(),
                        time_step,
                        &gas,
                        &mut rng,
                    )
                    .unwrap();
                assert_close(report.collision_fraction, 2.0 * time_step, 1e-15);
                dummies += report.dummy_collisions;
                collisions += report.collisions;
                anisotropy(&velocities) / before
            })
            .collect();

        // Half of the pairs are turned down.
        assert_close(dummies as f64 / collisions as f64, 0.5, 2e-3);

        let predicted = series_of_the_exponential(-time_step / 2.0, order);
        let (mean, error) = mean_and_error(&left);
        eprintln!(
            "order {order} with half the pairs dummies: measured {mean:.6} ± {error:.6}, predicted {predicted:.6}"
        );
        assert_measured(&left, predicted, 5e-4);
        for &other in others {
            assert_ruled_out(&left, series_of_the_exponential(-time_step / 2.0, other));
        }
        // Were the dummies to collide, the gas would relax at twice the rate.
        assert_ruled_out(&left, series_of_the_exponential(-time_step, order));
    }
}

#[test]
fn the_exact_weights_follow_the_collision_equation_at_a_step_of_any_length() {
    let gas = MaxwellMolecules::new(1.0);
    for zeta in [0.3, 1.0, 2.0] {
        let left: Vec<f64> = (0..24)
            .map(|run| {
                let mut rng = Rng::new(9000 + (10.0 * zeta) as u64 * 100 + run);
                let mut velocities = gas_at_rest(400_000, [2.2, 0.4, 0.4], &mut rng);
                let before = anisotropy(&velocities);
                HDsmc::new(Exact::up_to(zeta, 1e-6))
                    .collide(
                        Cell::new(&mut velocities, 4e5, 1.0),
                        &mut Carry::default(),
                        zeta,
                        &gas,
                        &mut rng,
                    )
                    .unwrap();
                anisotropy(&velocities) / before
            })
            .collect();
        let exact = (-zeta / 2.0).exp();
        let (mean, error) = mean_and_error(&left);
        eprintln!("exact weights, ζ = {zeta}: measured {mean:.6} ± {error:.6}, exact {exact:.6}");
        assert_measured(&left, exact, 5e-4);
        // Not what the first or the second order would leave of it.
        assert_ruled_out(&left, series_of_the_exponential(-zeta / 2.0, 1));
        if zeta >= 1.0 {
            assert_ruled_out(&left, series_of_the_exponential(-zeta / 2.0, 2));
        }
    }
}

#[test]
fn eq_31_each_group_has_the_anisotropy_of_its_histories() {
    let order = 4;
    let zeta = 0.35;
    let gas = MaxwellMolecules::new(1.0);

    // The anisotropy of each group, as a share of that of the gas before
    // the step, in each run.
    let mut seen: Vec<Vec<f64>> = vec![Vec::new(); order + 1];
    for run in 0..16 {
        let mut rng = Rng::new(2000 + run);
        let mut velocities = gas_at_rest(1_000_000, [2.2, 0.4, 0.4], &mut rng);
        let before = anisotropy(&velocities);

        let mut step = HDsmc::of_order(order);
        let mut memory = Carry::default();
        let volume = velocities.len() as f64;
        step.collide(
            Cell::new(&mut velocities, volume, 1.0),
            &mut memory,
            zeta,
            &gas,
            &mut rng,
        )
        .unwrap();

        for (group, seen) in seen.iter_mut().enumerate() {
            let members: Vec<Vector> = velocities
                .iter()
                .zip(step.groups())
                .filter(|&(_, &of)| usize::from(of) == group)
                .map(|(&velocity, _)| velocity)
                .collect();
            // About the gas as a whole, which is at rest but for its
            // scatter.
            let squares = |axis: usize| {
                members.iter().map(|v| v[axis] * v[axis]).sum::<f64>() / members.len() as f64
            };
            seen.push((squares(0) - 0.5 * (squares(1) + squares(2))) / before);
        }
    }

    for (group, seen) in seen.iter().enumerate() {
        let (mean, error) = mean_and_error(seen);
        eprintln!(
            "group {group}: anisotropy {mean:.5} ± {error:.5}, predicted {:.5}",
            anisotropy_of_group(group)
        );
        // Fine enough to tell a group from the next: the nearest two are
        // 5/16 and 35/128 apart, 0.04.
        assert_measured(seen, anisotropy_of_group(group), 5e-3);
    }
}

#[test]
fn many_steps_relax_the_anisotropy_as_the_order_predicts() {
    // Order, collision fraction, steps.
    let cases = [(1, 0.5, 8), (2, 0.5, 8), (3, 0.5, 8), (2, 0.25, 16)];
    for (order, zeta, steps) in cases {
        let left: Vec<f64> = (0..24)
            .map(|run| {
                let mut rng = Rng::new(3000 * order as u64 + run);
                let mut velocities = gas_at_rest(400_000, [2.2, 0.4, 0.4], &mut rng);
                let before = anisotropy(&velocities);
                relax(&mut velocities, order, zeta, steps, &mut rng);
                anisotropy(&velocities) / before
            })
            .collect();
        let predicted = anisotropy_left(order, zeta).powi(steps as i32);
        let (mean, error) = mean_and_error(&left);
        eprintln!(
            "order {order}, {steps} steps of {zeta}: measured {mean:.5} ± {error:.5}, predicted {predicted:.5}, exact {:.5}",
            (-zeta * steps as f64 / 2.0).exp()
        );
        assert_measured(&left, predicted, 1e-3);
    }
}

#[test]
fn one_step_leaves_the_heat_flux_that_its_order_predicts() {
    // The heat flux of Maxwell molecules decays as e^{-t/3}, and it is
    // linear in the distribution, so one step of order m leaves the series
    // of e^{-ζ/3} to order m. The second and the third order are 8e-4
    // apart here, too close for this run to tell: each is told from the
    // first, and the first from the second.
    let cases: [(usize, f64, &[usize]); 3] = [(1, 0.5, &[2]), (2, 0.5, &[1]), (3, 0.5, &[1])];
    for (order, zeta, others) in cases {
        let left: Vec<f64> = (0..32)
            .map(|run| {
                let mut rng = Rng::new(4000 * order as u64 + run);
                let mut velocities = gas_with_a_heat_flux(400_000, &mut rng);
                let before = heat_flux(&velocities);
                relax(&mut velocities, order, zeta, 1, &mut rng);
                heat_flux(&velocities) / before
            })
            .collect();
        let predicted = series_of_the_exponential(-zeta / 3.0, order);
        let (mean, error) = mean_and_error(&left);
        eprintln!(
            "order {order}, ζ = {zeta}: heat flux left {mean:.5} ± {error:.5}, predicted {predicted:.5}"
        );
        assert_measured(&left, predicted, 6e-4);
        for &other in others {
            assert_ruled_out(&left, series_of_the_exponential(-zeta / 3.0, other));
        }
    }
}

#[test]
fn the_share_of_particles_not_yet_collided_falls_by_the_first_share_each_step() {
    let particles = 200_000;
    let steps = 5;
    let gas = MaxwellMolecules::new(1.0);
    for (order, zeta) in [(1, 0.5), (2, 0.3), (3, 0.5), (4, 0.4)] {
        let mut rng = Rng::new(5000 + order as u64);
        let mut velocities = gas_at_rest(particles, [1.0; 3], &mut rng);
        let mut untouched = vec![true; particles];
        let mut step = HDsmc::of_order(order);
        let mut memory = Carry::default();
        for _ in 0..steps {
            step.collide(
                Cell::new(&mut velocities, particles as f64, 1.0),
                &mut memory,
                zeta,
                &gas,
                &mut rng,
            )
            .unwrap();
            for (untouched, &group) in untouched.iter_mut().zip(step.groups()) {
                *untouched &= group == 0;
            }
        }

        let share = untouched.iter().filter(|&&u| u).count() as f64 / particles as f64;
        let predicted = Series::new(order).shares(zeta)[0].powi(steps);
        let scatter = (predicted * (1.0 - predicted) / particles as f64).sqrt();
        assert_close(share, predicted, 4.0 * scatter);
    }
}

#[test]
fn the_fourth_moment_follows_the_bkw_solution() {
    // The BKW solution with K(t) = 1 - e^{-t/6}, started where K = 3/5.
    // Its fourth moment is 15 K (2 - K), which is 15 less 15 (1 - K)²: the
    // distance from 15 decays as e^{-t/3}.
    let k_at_the_start: f64 = 0.6;
    let distance_at_the_start = 15.0 * (1.0 - k_at_the_start).powi(2);

    // Order, collision fraction, steps: two mean collision times each.
    for (order, zeta, steps) in [(3, 0.25, 8), (2, 0.5, 4), (1, 0.5, 4)] {
        let moments: Vec<(f64, f64)> = (0..16)
            .map(|run| {
                let mut rng = Rng::new(6000 * order as u64 + run);
                let mut velocities = bkw_gas(1_000_000, k_at_the_start, &mut rng);
                let before = fourth_moment(&velocities);
                relax(&mut velocities, order, zeta, steps, &mut rng);
                (before, fourth_moment(&velocities))
            })
            .collect();

        // The gas starts as the BKW solution at K = 3/5.
        let before: Vec<f64> = moments.iter().map(|m| m.0).collect();
        assert_measured(&before, 15.0 - distance_at_the_start, 2e-2);

        // One step of order m leaves the series of e^{-ζ/3} of the distance.
        let after: Vec<f64> = moments.iter().map(|m| m.1).collect();
        let left = series_of_the_exponential(-zeta / 3.0, order).powi(steps as i32);
        let predicted = 15.0 - distance_at_the_start * left;
        let k = 1.0 - (1.0 - k_at_the_start) * (-zeta * steps as f64 / 6.0).exp();
        let (mean, error) = mean_and_error(&after);
        eprintln!(
            "order {order}, {steps} steps of {zeta}: fourth moment {mean:.4} ± {error:.4}, predicted {predicted:.4}, BKW {:.4}",
            15.0 * k * (2.0 - k)
        );
        assert_measured(&after, predicted, 2e-2);
    }
}

#[test]
fn a_gas_in_equilibrium_stays_as_it_is() {
    for order in 1..=5 {
        let zeta = 0.9 * Series::new(order).longest_step();
        let mut rng = Rng::new(7000 + order as u64);
        let mut velocities = gas_at_rest(1_000_000, [1.0; 3], &mut rng);
        relax(&mut velocities, order, zeta, 20, &mut rng);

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
}
