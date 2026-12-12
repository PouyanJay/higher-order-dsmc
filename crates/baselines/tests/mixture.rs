//! The checks on the two baselines in a mixture of gases: each is the
//! scheme of one gas when the gases are alike, keeps what a collision
//! keeps, and lets the drift between two gases of Maxwell molecules decay
//! in a step as it is known to: Bird's scheme as `e^{-x}`, Nanbu's as
//! `1 - x`. And each selects, and counts, the pairs of a bound for each
//! pair of gases.

use baselines::{Bird, Nanbu};
use hdsmc::gas::{MaxwellMolecules, Mixture};
use hdsmc::random::Rng;
use hdsmc::step::{Cell, CollisionStep};
use hdsmc::vector::Vector;

fn two_gases(
    counts: [usize; 2],
    drifts: [f64; 2],
    spread: f64,
    rng: &mut Rng,
) -> (Vec<Vector>, Vec<u8>) {
    let mut velocities = Vec::new();
    let mut gases = Vec::new();
    for gas in 0..2 {
        for _ in 0..counts[gas] {
            velocities.push([
                drifts[gas] + spread * rng.normal(),
                spread * rng.normal(),
                spread * rng.normal(),
            ]);
            gases.push(gas as u8);
        }
    }
    (velocities, gases)
}

fn cell<'a>(velocities: &'a mut [Vector], gases: &'a [u8]) -> Cell<'a> {
    let volume = velocities.len() as f64;
    Cell::new(velocities, volume, 1.0).of_gases(gases)
}

fn maxwell(masses: [f64; 2], rates: [f64; 3]) -> Mixture<MaxwellMolecules> {
    Mixture::of_two(
        masses,
        [
            MaxwellMolecules::new(rates[0]),
            MaxwellMolecules::new(rates[2]),
        ],
        MaxwellMolecules::new(rates[1]),
    )
}

/// The drift of the first gas less that of the second, along the first
/// axis.
fn drift(velocities: &[Vector], gases: &[u8]) -> f64 {
    let mut sum = [0.0; 2];
    let mut count = [0.0; 2];
    for (velocity, &gas) in velocities.iter().zip(gases) {
        sum[gas as usize] += velocity[0];
        count[gas as usize] += 1.0;
    }
    sum[0] / count[0] - sum[1] / count[1]
}

fn mean_and_error(of: &[f64]) -> (f64, f64) {
    let count = of.len() as f64;
    let mean = of.iter().sum::<f64>() / count;
    let spread = of.iter().map(|x| (x - mean) * (x - mean)).sum::<f64>() / (count - 1.0);
    (mean, (spread / count).sqrt())
}

/// One step of a scheme on two cold gases that drift through one another:
/// the share of the drift that is left, in some runs.
fn left_of_the_drift<S: CollisionStep>(
    mut scheme: impl FnMut() -> S,
    masses: [f64; 2],
    rates: [f64; 3],
    time_step: f64,
) -> (f64, f64) {
    let mixture = maxwell(masses, rates);
    let counts = [150_000, 350_000];
    let mut left = Vec::new();
    for run in 0..12 {
        let mut rng = Rng::new(500 + run);
        let drifts = [0.7, -0.7 * 0.3 * masses[0] / (0.7 * masses[1])];
        let (mut velocities, gases) = two_gases(counts, drifts, 0.0, &mut rng);
        let mut step = scheme();
        let mut memory = S::Memory::default();
        step.collide(
            cell(&mut velocities, &gases),
            &mut memory,
            time_step,
            &mixture,
            &mut rng,
        )
        .unwrap();
        left.push(drift(&velocities, &gases) / (drifts[0] - drifts[1]));
    }
    mean_and_error(&left)
}

#[test]
fn the_drift_between_two_gases_decays_in_a_step_as_each_scheme_has_it() {
    let masses = [9.98, 1.0];
    let rates = [0.2, 1.0, 0.2];
    let time_step = 0.65;
    // The rate κ₁₂ n (x₁ m₁ + x₂ m₂) / (m₁ + m₂), times the step.
    let x = rates[1] * (0.3 * masses[0] + 0.7 * masses[1]) / (masses[0] + masses[1]) * time_step;

    let (of_bird, error) = left_of_the_drift(Bird::new, masses, rates, time_step);
    assert!(
        (of_bird - (-x).exp()).abs() < 4.5 * error,
        "Bird: {of_bird} ± {error} against {}",
        (-x).exp()
    );
    let (of_nanbu, error) = left_of_the_drift(Nanbu::new, masses, rates, time_step);
    assert!(
        (of_nanbu - (1.0 - x)).abs() < 4.5 * error,
        "Nanbu: {of_nanbu} ± {error} against {}",
        1.0 - x
    );
    // The two are told apart.
    assert!((of_nanbu - (-x).exp()).abs() > 4.5 * error);
}

#[test]
fn two_gases_that_are_alike_are_one_gas_to_the_last_digit() {
    fn check<S: CollisionStep>(mut scheme: impl FnMut() -> S) {
        let mut rng = Rng::new(7);
        let (mut mixed, gases) = two_gases([300, 700], [0.5, -0.2], 1.0, &mut rng);
        let mut alone = mixed.clone();
        let mixture = maxwell([1.0, 1.0], [1.0, 1.0, 1.0]);
        let (mut step, mut step_alone) = (scheme(), scheme());
        let (mut memory, mut memory_alone) = (S::Memory::default(), S::Memory::default());
        let (mut of_the_mixture, mut of_the_gas) = (Rng::new(11), Rng::new(11));
        for _ in 0..5 {
            let a = step
                .collide(
                    cell(&mut mixed, &gases),
                    &mut memory,
                    0.7,
                    &mixture,
                    &mut of_the_mixture,
                )
                .unwrap();
            let volume = alone.len() as f64;
            let b = step_alone
                .collide(
                    Cell::new(&mut alone, volume, 1.0),
                    &mut memory_alone,
                    0.7,
                    &MaxwellMolecules::new(1.0),
                    &mut of_the_gas,
                )
                .unwrap();
            assert_eq!(a, b);
            assert_eq!(mixed, alone);
        }
    }
    check(Bird::new);
    check(Nanbu::new);
}

#[test]
fn a_step_keeps_the_momentum_and_the_energy_of_the_mixture() {
    fn check<S: CollisionStep>(mut step: S) {
        let masses = [9.98, 1.0];
        let mixture = maxwell(masses, [0.4, 1.0, 0.7]);
        let mut rng = Rng::new(3);
        let (mut velocities, gases) = two_gases([400, 600], [0.3, -0.4], 1.0, &mut rng);
        let kept = |velocities: &[Vector]| {
            let mut kept = [0.0; 4];
            for (velocity, &gas) in velocities.iter().zip(&gases) {
                let mass = masses[gas as usize];
                for axis in 0..3 {
                    kept[axis] += mass * velocity[axis];
                    kept[3] += 0.5 * mass * velocity[axis] * velocity[axis];
                }
            }
            kept
        };
        let before = kept(&velocities);
        let mut memory = S::Memory::default();
        for _ in 0..20 {
            step.collide(
                cell(&mut velocities, &gases),
                &mut memory,
                0.3,
                &mixture,
                &mut rng,
            )
            .unwrap();
        }
        let after = kept(&velocities);
        for which in 0..4 {
            assert!((after[which] - before[which]).abs() < 1e-9 * before[3]);
        }
        // And the gases have met: the velocities are not what they were.
        assert!(velocities.iter().any(|velocity| velocity[1].abs() > 3.0) || after != before);
    }
    check(Bird::new());
    check(Nanbu::new());
}

#[test]
fn the_pairs_selected_are_those_of_a_bound_for_each_pair_of_gases() {
    // Maxwell molecules: the bound of a pair of gases is its collision
    // rate, so a pair that is selected collides, and none is a dummy one.
    fn check<S: CollisionStep>(mut step: S) {
        let rates = [0.2, 1.0, 0.6];
        let counts = [3_000.0, 7_000.0];
        let mixture = maxwell([9.98, 1.0], rates);
        let mut rng = Rng::new(21);
        let (mut velocities, gases) = two_gases([3_000, 7_000], [0.3, -0.4], 1.0, &mut rng);
        let particles = counts[0] + counts[1];
        // The mean bound of two different particles of the cell.
        let mean = (counts[0] * (counts[0] - 1.0) * rates[0]
            + 2.0 * counts[0] * counts[1] * rates[1]
            + counts[1] * (counts[1] - 1.0) * rates[2])
            / (particles * (particles - 1.0));
        let (time_step, steps) = (0.4, 200);
        let mut memory = S::Memory::default();
        let (mut selected, mut dummy) = (0, 0);
        for _ in 0..steps {
            let report = step
                .collide(
                    cell(&mut velocities, &gases),
                    &mut memory,
                    time_step,
                    &mixture,
                    &mut rng,
                )
                .unwrap();
            // The pairs are drawn with the largest bound.
            assert_eq!(report.bound, 1.0);
            assert!((report.collision_fraction - time_step).abs() < 1e-12);
            selected += report.collisions;
            dummy += report.dummy_collisions;
        }
        assert_eq!(dummy, 0);
        // Of the N ζ / 2 pairs drawn in a step, the share `mean` is
        // selected: five standard deviations of that many coins.
        let drawn = 0.5 * particles * time_step * steps as f64;
        let expected = drawn * mean;
        let scatter = 5.0 * (drawn * mean * (1.0 - mean)).sqrt();
        assert!(
            (selected as f64 - expected).abs() < scatter,
            "{selected} against {expected} ± {scatter}"
        );
        // Fewer than are drawn, by far more than the scatter.
        assert!(drawn - selected as f64 > 20.0 * scatter);
    }
    check(Bird::new());
    check(Nanbu::new());
}
