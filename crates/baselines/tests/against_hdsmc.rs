//! H-DSMC of order 1 and Nanbu's scheme are the same method, written twice
//! with no code in common in the collision step. Here the two are held to
//! one another: what one leaves of a gas, the other must leave, within the
//! scatter. Bird's scheme, which is another method, must not.

#[path = "../../hdsmc/tests/common/mod.rs"]
mod common;

use baselines::{Bird, Nanbu};
use common::{anisotropy, fourth_moment, gas_at_rest, mean_and_error};
use hdsmc::HDsmc;
use hdsmc::gas::{GasModel, HardSpheres, MaxwellMolecules, VariableHardSpheres};
use hdsmc::random::Rng;
use hdsmc::step::{Cell, CollisionStep};

/// What a scheme left of a gas, in each of many runs.
#[derive(Default)]
struct Left {
    /// The anisotropy, as a share of what it was.
    anisotropy: Vec<f64>,
    /// The fourth moment of the speed.
    fourth_moment: Vec<f64>,
    /// The collisions that were not dummies, for each particle.
    collided: Vec<f64>,
    /// The share of the particles that no pair selected.
    untouched: Vec<f64>,
}

/// Takes a gas that is hotter along one axis through `steps` steps of the
/// length `time_step`, in each of `runs` runs of `cells` cells of
/// `particles` particles. The number density is one, so for Maxwell
/// molecules of unit rate the time step is the collision fraction.
#[allow(clippy::too_many_arguments)]
fn relax<S: CollisionStep + Clone, G: GasModel + ?Sized>(
    step: &S,
    gas: &G,
    particles: usize,
    cells: usize,
    time_step: f64,
    steps: usize,
    runs: u64,
    seed: u64,
) -> Left {
    let mut left = Left::default();
    let mut step = step.clone();
    for run in 0..runs {
        let mut rng = Rng::new(seed + run);
        let (mut before, mut after, mut fourth) = (0.0, 0.0, 0.0);
        let (mut collided, mut untouched) = (0, 0);
        for _ in 0..cells {
            let mut velocities = gas_at_rest(particles, [1.8, 0.6, 0.6], &mut rng);
            let start = velocities.clone();
            before += anisotropy(&velocities);
            let mut memory = S::Memory::default();
            for _ in 0..steps {
                // The time step is the same at every step, as it is in a
                // domain. A cell whose bound makes it longer than the first
                // order can take is refused, by both schemes alike.
                if let Ok(report) = step.collide(
                    Cell::new(&mut velocities, particles as f64, 1.0),
                    &mut memory,
                    time_step,
                    gas,
                    &mut rng,
                ) {
                    collided += report.collisions - report.dummy_collisions;
                }
            }
            after += anisotropy(&velocities);
            fourth += fourth_moment(&velocities);
            untouched += velocities
                .iter()
                .zip(&start)
                .filter(|(after, before)| after == before)
                .count();
        }
        let all = (cells * particles) as f64;
        left.anisotropy.push(after / before);
        left.fourth_moment.push(fourth / cells as f64);
        left.collided.push(2.0 * collided as f64 / all);
        left.untouched.push(untouched as f64 / all);
    }
    left
}

/// How far apart two measurements are, in standard errors of their
/// difference.
fn apart(first: &[f64], second: &[f64]) -> f64 {
    let (first, first_error) = mean_and_error(first);
    let (second, second_error) = mean_and_error(second);
    if first == second {
        return 0.0;
    }
    (first - second).abs() / first_error.hypot(second_error)
}

/// Checks that H-DSMC of order 1 and Nanbu's scheme leave the same, and
/// that Bird's scheme leaves another anisotropy.
fn check<G: GasModel + ?Sized>(
    name: &str,
    gas: &G,
    particles: usize,
    cells: usize,
    time_step: f64,
    steps: usize,
) {
    let runs = 24;
    let seed = particles as u64;
    let first_order = relax(
        &HDsmc::of_order(1),
        gas,
        particles,
        cells,
        time_step,
        steps,
        runs,
        seed,
    );
    let nanbu = relax(
        &Nanbu::new(),
        gas,
        particles,
        cells,
        time_step,
        steps,
        runs,
        1000 + seed,
    );
    let bird = relax(
        &Bird::new(),
        gas,
        particles,
        cells,
        time_step,
        steps,
        runs,
        2000 + seed,
    );

    let measured = |what: &str, of: &dyn Fn(&Left) -> &Vec<f64>| {
        let (a, a_error) = mean_and_error(of(&first_order));
        let (b, b_error) = mean_and_error(of(&nanbu));
        let (c, _) = mean_and_error(of(&bird));
        let sigmas = apart(of(&first_order), of(&nanbu));
        eprintln!(
            "{name}, {particles} particles, {steps} steps of {time_step}, {what}: order 1 {a:.5} ± {a_error:.5}, Nanbu {b:.5} ± {b_error:.5} ({sigmas:.1} apart), Bird {c:.5}"
        );
        assert!(
            sigmas <= 4.0,
            "{name}, {particles} particles, {what}: {a} ± {a_error} and {b} ± {b_error}"
        );
    };
    measured("anisotropy left", &|left| &left.anisotropy);
    measured("fourth moment", &|left| &left.fourth_moment);
    measured("collisions for each particle", &|left| &left.collided);
    measured("share not selected", &|left| &left.untouched);

    // The check can tell: Bird's scheme, at the same step and with as many
    // pairs, is far from both.
    for other in [&nanbu, &first_order] {
        assert!(apart(&bird.anisotropy, &other.anisotropy) > 6.0);
        assert!(apart(&bird.untouched, &other.untouched) > 6.0);
    }
}

#[test]
fn order_one_and_nanbus_scheme_agree_for_maxwell_molecules() {
    let gas = MaxwellMolecules::new(1.0);
    check("Maxwell molecules", &gas, 200_000, 1, 0.5, 4);
    check("Maxwell molecules", &gas, 200_000, 1, 1.0, 2);
}

#[test]
fn order_one_and_nanbus_scheme_agree_for_hard_spheres() {
    // The bound of 200 000 particles is near 13 for hard spheres and near
    // 4 for these variable hard spheres: collision fractions near 0.8.
    check("hard spheres", &HardSpheres::new(1.0), 200_000, 1, 0.06, 8);
    check(
        "variable hard spheres",
        &VariableHardSpheres::new(1.0, 1.0, 0.74),
        200_000,
        1,
        0.2,
        8,
    );
}

#[test]
fn order_one_and_nanbus_scheme_agree_in_small_cells() {
    // Ten particles and seven: with seven, part of a pair is left over at
    // every step, and both schemes carry it to the next.
    let gas = MaxwellMolecules::new(1.0);
    check("Maxwell molecules", &gas, 10, 20_000, 0.5, 4);
    check("Maxwell molecules", &gas, 7, 30_000, 0.5, 4);
    // The bound of ten particles is near 5: collision fractions near 0.7.
    check("hard spheres", &HardSpheres::new(1.0), 10, 20_000, 0.14, 8);
}
