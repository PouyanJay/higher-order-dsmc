//! Test 1: a beam into a gas at rest.
//!
//! A gas of Maxwell molecules at rest in equilibrium, and in it a thin
//! beam of the same molecules that all start with one velocity. Measured:
//! the share of the beam that has not yet collided, step by step. Against:
//! `e^{-t}`, with `t` in mean collision times.
//!
//! One step of the method of order `m` leaves `Σ_{k ≤ m} (-ζ)^k / k!` of
//! the beam, the share of its group 0, and Bird's scheme leaves `e^{-ζ}`.
//!
//! A particle has not yet collided as long as it has the velocity that it
//! started with. Two particles of exactly one velocity would be left as
//! they were by a collision with each other, and would be counted as not
//! yet collided, a tenth of the time in a beam that is a tenth of the gas.
//! So the particles of the beam differ by a millionth of the thermal
//! speed, [`SPREAD_OF_THE_BEAM`]: one velocity to all that the gas can
//! tell, and every collision of a beam particle is seen.

use std::collections::BTreeMap;

use hdsmc::Tally;
use hdsmc::gas::MaxwellMolecules;
use hdsmc::math::exp;
use hdsmc::random::Rng;
use hdsmc::vector::Vector;

use crate::exact::power;
use crate::gas::{bring_to_rest_at_unit_temperature, gas_at_rest, share_not_yet_collided};
use crate::method::Scheme;
use crate::request::{
    Request, Settings, methods_of_every_comparison, steps_of_every_comparison, stream, stream_of,
};
use crate::result::{Counted, Curve, Line, Measured, Point, TestResult, evenly};

pub(crate) const QUANTITY: &str = "the share of the beam that has not yet collided";

/// How far the particles of the beam are from one velocity, in thermal
/// speeds: the width of their scatter along each axis.
pub const SPREAD_OF_THE_BEAM: f64 = 1e-6;

/// The name of the test in the article.
pub const TITLE: &str = "A beam into a gas at rest";

/// The gas of the test.
pub const GAS: &str = "Maxwell molecules";

/// What the test runs with, unless the request says otherwise.
pub fn settings() -> Settings {
    Settings {
        particles: 50_000,
        runs: 8,
        seed: 1,
        collision_fractions: steps_of_every_comparison(),
        methods: methods_of_every_comparison(),
        time: 3.0,
        beam_share: 0.1,
        beam_speed: 4.0,
    }
}

/// A gas at rest at unit temperature with a beam in it: the first `beam`
/// particles are the beam, scattered about its velocity by `spread`.
pub(crate) fn a_beam_in_a_gas(
    particles: usize,
    beam: usize,
    of_the_beam: Vector,
    spread: f64,
    rng: &mut Rng,
) -> Vec<Vector> {
    let mut gas = gas_at_rest(particles - beam, [1.0; 3], rng);
    bring_to_rest_at_unit_temperature(&mut gas);
    let mut velocities: Vec<Vector> = (0..beam)
        .map(|_| {
            if spread > 0.0 {
                [
                    of_the_beam[0] + spread * rng.normal(),
                    of_the_beam[1] + spread * rng.normal(),
                    of_the_beam[2] + spread * rng.normal(),
                ]
            } else {
                of_the_beam
            }
        })
        .collect();
    velocities.extend(gas);
    velocities
}

/// The particles of the beam.
pub(crate) fn particles_of_the_beam(settings: &Settings) -> usize {
    ((settings.beam_share * settings.particles as f64).round() as usize).max(1)
}

pub fn run(request: &Request) -> Result<TestResult, String> {
    let settings = request.settings(settings())?;
    let gas = MaxwellMolecules::new(1.0);
    let beam = particles_of_the_beam(&settings);
    let of_the_beam = [settings.beam_speed, 0.0, 0.0];
    let cases = settings.cases();
    let steps_of = |zeta: f64| ((settings.time / zeta).round() as usize).max(1);

    // The share left after each step of each case, in each run.
    let mut left: Vec<Vec<Vec<f64>>> = cases
        .iter()
        .map(|&(_, zeta)| vec![Vec::with_capacity(settings.runs); steps_of(zeta)])
        .collect();
    let mut tallies = vec![Tally::new(); cases.len()];

    for seed in settings.seeds() {
        let start = a_beam_in_a_gas(
            settings.particles,
            beam,
            of_the_beam,
            SPREAD_OF_THE_BEAM,
            &mut stream(seed, &[0]),
        );
        for (case, &(method, zeta)) in cases.iter().enumerate() {
            let mut rng = stream_of(seed, method, zeta, 0);
            let mut velocities = start.clone();
            let mut scheme = Scheme::new(method, zeta);
            for left in &mut left[case] {
                // The number density and the collision rate are one: the
                // time step is the collision fraction.
                let report = scheme
                    .collide(&mut velocities, zeta, &gas, &mut rng)
                    .map_err(|refused| refused.to_string())?;
                tallies[case].add(&report);
                left.push(share_not_yet_collided(&velocities, &start, beam));
            }
        }
    }

    let curves = cases
        .iter()
        .enumerate()
        .map(|(case, &(method, zeta))| {
            let mut points = vec![Point {
                x: 0.0,
                quantity: None,
                measured: Measured::known(1.0, settings.runs),
                exact: 1.0,
                predicted: Some(1.0),
                off: Measured::known(0.0, settings.runs),
                pairs_for_each_particle: None,
            }];
            points.extend(left[case].iter().enumerate().map(|(step, left)| {
                let steps = step + 1;
                let time = steps as f64 * zeta;
                let exact = exp(-time);
                let off: Vec<f64> = left.iter().map(|share| share - exact).collect();
                Point {
                    x: time,
                    quantity: None,
                    measured: Measured::of(left),
                    exact,
                    predicted: Some(power(method.leaves(zeta), steps)),
                    off: Measured::of(&off),
                    pairs_for_each_particle: None,
                }
            }));
            Curve {
                quantity: QUANTITY.to_string(),
                method,
                label: method.label(),
                collision_fraction: Some(zeta),
                longest_step: method.longest_step(),
                points,
                counted: Counted::from(&tallies[case]),
            }
        })
        .collect();

    let times = evenly(0.0, settings.time, 121);
    let mut result = TestResult {
        test: 1,
        title: TITLE.to_string(),
        gas: GAS.to_string(),
        version: env!("CARGO_PKG_VERSION").to_string(),
        x: "time, in mean collision times".to_string(),
        particles: settings.particles,
        seeds: settings.seeds(),
        parameters: BTreeMap::from([
            ("time".to_string(), settings.time),
            ("beam_share".to_string(), settings.beam_share),
            ("beam_speed".to_string(), settings.beam_speed),
            ("particles_of_the_beam".to_string(), beam as f64),
            ("spread_of_the_beam".to_string(), SPREAD_OF_THE_BEAM),
        ]),
        curves,
        lines: vec![Line {
            name: "the exact answer".to_string(),
            quantity: None,
            method: None,
            collision_fraction: None,
            y: times.iter().map(|&time| exp(-time)).collect(),
            x: times,
        }],
        cells_large_enough: true,
        notes: Vec::new(),
    };
    result.judge_the_cells();
    Ok(result)
}
