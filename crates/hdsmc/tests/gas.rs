//! The checks on the collision models.

mod common;

use common::{assert_close, gas_at_rest};
use hdsmc::gas::{
    GasModel, HardSpheres, MaxwellMolecules, VariableHardSpheres, relative_speed_bound,
};
use hdsmc::random::Rng;
use hdsmc::vector::{Vector, norm, sub};
use std::f64::consts::PI;

const SPEEDS: [f64; 6] = [0.0, 0.01, 0.5, 1.0, 3.0, 40.0];

fn largest_relative_speed(velocities: &[Vector]) -> f64 {
    let mut largest: f64 = 0.0;
    for (i, &a) in velocities.iter().enumerate() {
        for &b in &velocities[i + 1..] {
            largest = largest.max(norm(sub(a, b)));
        }
    }
    largest
}

#[test]
fn maxwell_molecules_collide_at_one_rate() {
    let gas = MaxwellMolecules::new(2.5);
    for speed in SPEEDS {
        assert_eq!(gas.collision_rate(speed), 2.5);
    }
    assert_eq!(gas.bound(&[]), 2.5);
    assert_eq!(gas.bound(&[[1.0, 2.0, 3.0], [-4.0, 0.0, 9.0]]), 2.5);
}

#[test]
fn hard_spheres_collide_at_a_rate_proportional_to_the_relative_speed() {
    let gas = HardSpheres::new(2.0);
    for speed in SPEEDS {
        assert_eq!(gas.collision_rate(speed), 2.0 * speed);
    }
    let by_diameter = HardSpheres::with_diameter(3.0);
    assert_close(by_diameter.collision_rate(1.0), PI * 9.0, 1e-13);
}

#[test]
fn variable_hard_spheres_have_the_reference_cross_section_at_the_reference_speed() {
    for omega in [0.5, 0.6, 0.74, 0.81, 1.0] {
        let gas = VariableHardSpheres::new(2.0, 3.0, omega);
        // σ_T c_r at c_r = c_ref is σ_ref c_ref.
        assert_close(gas.collision_rate(3.0), 6.0, 1e-13);
        // σ_T = σ_ref (c_ref / c_r)^(2ω - 1) at any other speed.
        for speed in [0.01, 0.5, 1.0, 40.0] {
            let cross_section = 2.0 * (3.0_f64 / speed).powf(2.0 * omega - 1.0);
            assert_close(
                gas.collision_rate(speed) / (cross_section * speed),
                1.0,
                1e-12,
            );
        }
    }
}

#[test]
fn variable_hard_spheres_are_hard_spheres_and_maxwell_molecules_at_the_ends() {
    let as_hard_spheres = VariableHardSpheres::new(2.0, 3.0, 0.5);
    let hard_spheres = HardSpheres::new(2.0);
    let as_maxwell_molecules = VariableHardSpheres::new(2.0, 3.0, 1.0);
    let maxwell_molecules = MaxwellMolecules::new(6.0);
    for speed in SPEEDS {
        assert_close(
            as_hard_spheres.collision_rate(speed),
            hard_spheres.collision_rate(speed),
            1e-12,
        );
        assert_close(
            as_maxwell_molecules.collision_rate(speed),
            maxwell_molecules.collision_rate(speed),
            1e-12,
        );
    }
}

#[test]
fn the_bound_of_the_relative_speed_holds_for_every_pair_and_is_not_loose() {
    let mut rng = Rng::new(11);
    assert_eq!(relative_speed_bound(&[]), 0.0);
    assert_eq!(relative_speed_bound(&[[1.0, -2.0, 3.0]]), 0.0);
    assert_eq!(relative_speed_bound(&[[1.0, -2.0, 3.0]; 5]), 0.0);

    for particles in [2, 3, 10, 200] {
        for temperatures in [[1.0, 1.0, 1.0], [2.2, 0.4, 0.4], [1e-6, 1.0, 9.0]] {
            for _ in 0..20 {
                let mut velocities = gas_at_rest(particles, temperatures, &mut rng);
                // A gas that moves as a whole has the same relative speeds.
                for velocity in &mut velocities {
                    velocity[0] += 100.0;
                }
                let largest = largest_relative_speed(&velocities);
                let bound = relative_speed_bound(&velocities);
                assert!(
                    bound >= largest * (1.0 - 1e-12),
                    "{bound} is below {largest}"
                );
                // The diagonal of the box is at most √3 times its longest
                // side, and no side is longer than the largest relative
                // speed.
                assert!(bound <= 3.0_f64.sqrt() * largest * (1.0 + 1e-12));
            }
        }
    }
}

#[test]
fn the_bound_of_a_model_is_not_below_the_rate_of_any_pair() {
    let mut rng = Rng::new(12);
    let models: [&dyn GasModel; 4] = [
        &MaxwellMolecules::new(1.5),
        &HardSpheres::new(0.7),
        &VariableHardSpheres::new(0.7, 2.0, 0.74),
        &VariableHardSpheres::new(0.7, 2.0, 0.95),
    ];
    for model in models {
        for _ in 0..20 {
            let velocities = gas_at_rest(100, [2.2, 0.4, 0.4], &mut rng);
            let bound = model.bound(&velocities);
            for (i, &a) in velocities.iter().enumerate() {
                for &b in &velocities[i + 1..] {
                    let rate = model.collision_rate(norm(sub(a, b)));
                    assert!(rate <= bound * (1.0 + 1e-12));
                }
            }
        }
    }
}

#[test]
fn a_collision_keeps_the_relative_speed_and_forgets_the_direction() {
    let mut rng = Rng::new(13);
    let gas = MaxwellMolecules::new(1.0);
    let before = [3.0, -4.0, 12.0];
    let draws = 400_000;
    let mut sum = [0.0; 3];
    let mut sum_of_squares = [0.0; 3];
    for _ in 0..draws {
        let after = gas.scatter(before, 13.0, &mut rng);
        assert_close(norm(after), 13.0, 1e-12);
        for axis in 0..3 {
            sum[axis] += after[axis] / 13.0;
            sum_of_squares[axis] += after[axis] * after[axis] / 169.0;
        }
    }
    for axis in 0..3 {
        assert_close(sum[axis] / f64::from(draws), 0.0, 5e-3);
        assert_close(sum_of_squares[axis] / f64::from(draws), 1.0 / 3.0, 3e-3);
    }
}

#[test]
#[should_panic(expected = "between 1/2 and 1")]
fn variable_hard_spheres_softer_than_maxwell_molecules_are_refused() {
    let _ = VariableHardSpheres::new(1.0, 1.0, 1.2);
}

#[test]
#[should_panic(expected = "must be positive")]
fn a_collision_rate_of_zero_is_refused() {
    let _ = MaxwellMolecules::new(0.0);
}
