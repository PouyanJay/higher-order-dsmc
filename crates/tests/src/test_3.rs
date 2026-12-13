//! Test 3: a relaxation known for all time.
//!
//! A gas of Maxwell molecules at rest that starts far from equilibrium,
//! its particles crowded round one speed: the BKW solution where it is
//! farthest from equilibrium. Measured: the fourth moment of the speed,
//! and the share of the particles that are faster than 3.5 thermal speeds.
//! Against: the exact solution of Bobylev and of Krook and Wu.
//!
//! The fourth moment is linear in the distribution and relaxes at a third
//! of the collision rate, so the method of order `m` leaves the series of
//! `e^{-ζ/3}` to that order of its distance from equilibrium. The share of
//! fast particles is linear too, but it does not relax at one rate, and
//! there is no such formula for it.

use std::collections::BTreeMap;

use hdsmc::Tally;
use hdsmc::gas::MaxwellMolecules;

use crate::exact::{Bkw, power};
use crate::gas::{bkw_gas, bring_to_rest_at_unit_temperature, fourth_moment_and_share_beyond};
use crate::method::Scheme;
use crate::request::{
    Request, Settings, methods_of_every_comparison, steps_of_every_comparison, stream, stream_of,
};
use crate::result::{Counted, Curve, Line, Measured, Point, TestResult, evenly};

pub(crate) const FOURTH_MOMENT: &str = "the fourth moment of the speed";
pub(crate) const FAST_PARTICLES: &str =
    "the share of the particles that are faster than 3.5 thermal speeds";

/// The speed beyond which a particle is counted as fast, in thermal
/// speeds `√(kT/m)`.
pub(crate) const FAST: f64 = 3.5;

/// The name of the test in the article.
pub const TITLE: &str = "A relaxation known for all time";

/// The gas of the test.
pub const GAS: &str = "Maxwell molecules";

/// What the test runs with, unless the request says otherwise.
pub fn settings() -> Settings {
    Settings {
        particles: 40_000,
        runs: 4,
        seed: 1,
        collision_fractions: steps_of_every_comparison(),
        methods: methods_of_every_comparison(),
        time: 9.0,
        // There is no beam in this test.
        beam_share: 0.1,
        beam_speed: 4.0,
    }
}

pub fn run(request: &Request) -> Result<TestResult, String> {
    let settings = request.settings(settings())?;
    let gas = MaxwellMolecules::new(1.0);
    let bkw = Bkw::from_the_farthest();
    let cases = settings.cases();
    let steps_of = |zeta: f64| ((settings.time / zeta).round() as usize).max(1);

    // For each case: the fourth moment and the share of fast particles at
    // the start and after each step, in each run.
    let mut measured: Vec<[Vec<Vec<f64>>; 2]> = cases
        .iter()
        .map(|&(_, zeta)| {
            let points = steps_of(zeta) + 1;
            [
                vec![Vec::with_capacity(settings.runs); points],
                vec![Vec::with_capacity(settings.runs); points],
            ]
        })
        .collect();
    let mut tallies = vec![Tally::new(); cases.len()];

    for seed in settings.seeds() {
        let mut start = bkw_gas(
            settings.particles,
            bkw.k_at_the_start,
            &mut stream(seed, &[0]),
        );
        bring_to_rest_at_unit_temperature(&mut start);
        for (case, &(method, zeta)) in cases.iter().enumerate() {
            let mut rng = stream_of(seed, method, zeta, 0);
            let mut velocities = start.clone();
            let mut scheme = Scheme::new(method, zeta);
            for point in 0..=steps_of(zeta) {
                if point > 0 {
                    let report = scheme
                        .collide(&mut velocities, zeta, &gas, &mut rng)
                        .map_err(|refused| refused.to_string())?;
                    tallies[case].add(&report);
                }
                let (fourth, fast) = fourth_moment_and_share_beyond(&velocities, FAST);
                measured[case][0][point].push(fourth);
                measured[case][1][point].push(fast);
            }
        }
    }

    let distance_at_the_start = 15.0 - bkw.fourth_moment(0.0);
    let mut curves = Vec::new();
    for (which, quantity) in [FOURTH_MOMENT, FAST_PARTICLES].into_iter().enumerate() {
        for (case, &(method, zeta)) in cases.iter().enumerate() {
            let points = measured[case][which]
                .iter()
                .enumerate()
                .map(|(steps, samples)| {
                    let time = steps as f64 * zeta;
                    let exact = if which == 0 {
                        bkw.fourth_moment(time)
                    } else {
                        bkw.share_beyond(FAST, time)
                    };
                    let predicted = if which == 0 {
                        Some(
                            15.0 - distance_at_the_start
                                * power(method.leaves_at(zeta / 3.0, zeta), steps),
                        )
                    } else if method.order().is_none() {
                        Some(exact)
                    } else {
                        None
                    };
                    let off: Vec<f64> = samples.iter().map(|sample| sample - exact).collect();
                    Point {
                        x: time,
                        quantity: None,
                        measured: Measured::of(samples),
                        exact,
                        predicted,
                        off: Measured::of(&off),
                        pairs_for_each_particle: None,
                    }
                })
                .collect();
            curves.push(Curve {
                quantity: quantity.to_string(),
                method,
                label: method.label(),
                collision_fraction: Some(zeta),
                longest_step: method.longest_step(),
                points,
                counted: Counted::from(&tallies[case]),
            });
        }
    }

    let times = evenly(0.0, settings.time, 121);
    let mut result = TestResult {
        test: 3,
        title: TITLE.to_string(),
        gas: GAS.to_string(),
        version: env!("CARGO_PKG_VERSION").to_string(),
        x: "time, in mean collision times".to_string(),
        particles: settings.particles,
        seeds: settings.seeds(),
        parameters: BTreeMap::from([
            ("time".to_string(), settings.time),
            ("k_at_the_start".to_string(), bkw.k_at_the_start),
            ("fast_beyond".to_string(), FAST),
            ("fourth_moment_in_equilibrium".to_string(), 15.0),
            (
                "fast_particles_in_equilibrium".to_string(),
                crate::exact::share_of_a_maxwellian_beyond(FAST),
            ),
        ]),
        curves,
        lines: vec![
            Line {
                name: "the exact answer".to_string(),
                quantity: Some(FOURTH_MOMENT.to_string()),
                method: None,
                collision_fraction: None,
                y: times.iter().map(|&time| bkw.fourth_moment(time)).collect(),
                x: times.clone(),
            },
            Line {
                name: "the exact answer".to_string(),
                quantity: Some(FAST_PARTICLES.to_string()),
                method: None,
                collision_fraction: None,
                y: times
                    .iter()
                    .map(|&time| bkw.share_beyond(FAST, time))
                    .collect(),
                x: times,
            },
        ],
        cells_large_enough: true,
        notes: Vec::new(),
    };
    result.judge_the_cells();
    Ok(result)
}
