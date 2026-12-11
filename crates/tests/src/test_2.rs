//! Test 2: the same beam among hard spheres.
//!
//! The beam of Test 1 in a gas of hard spheres, where a fast particle
//! sweeps through more gas in a step than a slow one. Measured: the share
//! of the beam that has not yet collided. Against: `e^{-t/τ_b}`, with
//! `τ_b` the mean time between the collisions of a particle of the beam's
//! speed, which the kinetic theory of gases gives in closed form.
//!
//! Here the collision rate is not one number. Every step is taken at the
//! collision fraction `ζ` of the test, which is set with the bound of the
//! rate, so its length is `ζ / n (σ_T c_r)_max` and follows the bound from
//! step to step. The bound rises a little as the beam is scattered, and
//! the steps shorten with it. A pair that the acceptance test turns down has not
//! collided: its particles keep their velocities, and a particle of the
//! beam among them is still of the beam.
//!
//! The beam is thin and not infinitely so. Its own particles do not meet
//! one another, being at rest to each other, so the gas that it sweeps
//! through is the rest of the cell: `τ_b` is taken for that density.
//!
//! The beam also heats the gas that it is scattered in, which the closed
//! form does not have, and the warmer gas meets it a little more often. A
//! beam of 2% of the gas lies below `e^{-t/τ_b}` by 0.3% of its share
//! after one `τ_b` and by 0.75% after two, for every method alike, and the
//! effect goes as the share of the beam. That is below the scatter of the
//! runs that a page makes. A run that is to tell the second order from the
//! third needs a thinner beam.

use std::cell::Cell;
use std::collections::BTreeMap;

use hdsmc::Tally;
use hdsmc::gas::{GasModel, HardSpheres};
use hdsmc::math::exp;
use hdsmc::random::Rng;
use hdsmc::vector::Vector;

use crate::exact::collision_rate_among_hard_spheres;
use crate::gas::share_not_yet_collided;
use crate::method::Scheme;
use crate::request::{
    Request, Settings, methods_of_every_comparison, steps_of_every_comparison, stream, stream_of,
};
use crate::result::{Counted, Curve, Line, Measured, Point, TestResult, evenly};
use crate::test_1::{QUANTITY, a_beam_in_a_gas, particles_of_the_beam};

/// The name of the test in the article.
pub const TITLE: &str = "The same beam among hard spheres";

/// The gas of the test.
pub const GAS: &str = "Hard spheres";

/// What the test runs with, unless the request says otherwise.
pub fn settings() -> Settings {
    Settings {
        particles: 20_000,
        runs: 8,
        seed: 1,
        collision_fractions: steps_of_every_comparison(),
        methods: methods_of_every_comparison(),
        time: 2.0,
        beam_share: 0.02,
        beam_speed: 4.0,
    }
}

/// Hard spheres whose bound of the collision rate is found once a step.
///
/// The length of a step is set from the bound, and the step then asks for
/// the bound itself. Finding it is a pass over every particle of the cell,
/// which in a cell of this size costs more than the collisions of the
/// step, so the one that the test found is handed to the step.
struct BoundOnce {
    gas: HardSpheres,
    bound: Cell<f64>,
}

impl BoundOnce {
    fn new(gas: HardSpheres) -> Self {
        Self {
            gas,
            bound: Cell::new(0.0),
        }
    }

    /// Finds the bound of the cell as it is now, and keeps it for the
    /// step that follows.
    fn find(&self, velocities: &[Vector]) -> f64 {
        self.bound.set(self.gas.bound(velocities));
        self.bound.get()
    }
}

impl GasModel for BoundOnce {
    fn collision_rate(&self, relative_speed: f64) -> f64 {
        self.gas.collision_rate(relative_speed)
    }

    fn bound(&self, _velocities: &[Vector]) -> f64 {
        self.bound.get()
    }

    fn scatter(&self, relative_velocity: Vector, relative_speed: f64, rng: &mut Rng) -> Vector {
        self.gas.scatter(relative_velocity, relative_speed, rng)
    }
}

/// One step of one run.
#[derive(Clone, Copy)]
struct Sample {
    /// The time since the start, in `τ_b`.
    time: f64,
    /// The share of the beam that is left.
    left: f64,
    /// What the method is to leave by its order.
    predicted: f64,
}

pub fn run(request: &Request) -> Result<TestResult, String> {
    let settings = request.settings(settings())?;
    // Unit cross section and unit number density.
    let gas = BoundOnce::new(HardSpheres::new(1.0));
    let beam = particles_of_the_beam(&settings);
    let of_the_beam = [settings.beam_speed, 0.0, 0.0];
    let rest_of_the_cell = (settings.particles - beam) as f64 / settings.particles as f64;
    let time_between_collisions =
        1.0 / collision_rate_among_hard_spheres(settings.beam_speed, rest_of_the_cell, 1.0);
    let cases = settings.cases();

    // For each case, the samples of each step, run by run.
    let mut samples: Vec<Vec<Vec<Sample>>> = vec![Vec::new(); cases.len()];
    let mut tallies = vec![Tally::new(); cases.len()];

    for (run, seed) in settings.seeds().into_iter().enumerate() {
        let start = a_beam_in_a_gas(
            settings.particles,
            beam,
            of_the_beam,
            // Here the particles of the beam have one velocity exactly:
            // two of them are at rest to each other, and hard spheres at
            // rest to each other do not collide.
            0.0,
            &mut stream(seed, &[0]),
        );
        for (case, &(method, zeta)) in cases.iter().enumerate() {
            let mut rng = stream_of(seed, method, zeta, 0);
            let mut velocities = start.clone();
            let mut scheme = Scheme::new(method, zeta);
            let mut time = 0.0;
            let mut predicted = 1.0;
            let mut step = 0;
            // The first run goes on until the time asked for is reached,
            // and every run after it takes as many steps, so that the
            // runs can be set side by side step for step.
            while if run == 0 {
                time < settings.time
            } else {
                step < samples[case].len()
            } {
                // The number density is one, so this step has the
                // collision fraction ζ.
                let time_step = zeta / gas.find(&velocities);
                let report = scheme
                    .collide(&mut velocities, time_step, &gas, &mut rng)
                    .map_err(|refused| refused.to_string())?;
                tallies[case].add(&report);
                time += time_step / time_between_collisions;
                predicted *= method.leaves(time_step / time_between_collisions);
                if run == 0 {
                    samples[case].push(Vec::with_capacity(settings.runs));
                }
                samples[case][step].push(Sample {
                    time,
                    left: share_not_yet_collided(&velocities, &start, beam),
                    predicted,
                });
                step += 1;
            }
        }
    }

    let mean = |of: &dyn Fn(&Sample) -> f64, samples: &[Sample]| {
        samples.iter().map(of).sum::<f64>() / samples.len() as f64
    };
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
            points.extend(samples[case].iter().map(|samples| {
                let left: Vec<f64> = samples.iter().map(|sample| sample.left).collect();
                // Each run is set against the exact answer at its own
                // time.
                let off: Vec<f64> = samples
                    .iter()
                    .map(|sample| sample.left - exp(-sample.time))
                    .collect();
                Point {
                    x: mean(&|sample| sample.time, samples),
                    quantity: None,
                    measured: Measured::of(&left),
                    exact: mean(&|sample| exp(-sample.time), samples),
                    predicted: Some(mean(&|sample| sample.predicted, samples)),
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
        .collect::<Vec<Curve>>();

    let longest = curves
        .iter()
        .filter_map(|curve| curve.points.last().map(|point| point.x))
        .fold(settings.time, f64::max);
    let times = evenly(0.0, longest, 121);
    let mut result = TestResult {
        test: 2,
        title: TITLE.to_string(),
        gas: GAS.to_string(),
        version: env!("CARGO_PKG_VERSION").to_string(),
        x: "time, in mean times between the collisions of a particle of the beam".to_string(),
        particles: settings.particles,
        seeds: settings.seeds(),
        parameters: BTreeMap::from([
            ("time".to_string(), settings.time),
            ("beam_share".to_string(), settings.beam_share),
            ("beam_speed".to_string(), settings.beam_speed),
            ("particles_of_the_beam".to_string(), beam as f64),
            (
                "time_between_collisions_of_the_beam".to_string(),
                time_between_collisions,
            ),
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
        notes: vec![
            "Every step is taken at its collision fraction, which is set with the bound of the \
             collision rate: the length of a step follows the bound, and the times of a curve \
             are the means of its runs."
                .to_string(),
            "The beam heats the gas as it is scattered, which the exact answer does not have: \
             every method lies below it by about 0.15% of the share for each percent of the \
             gas that is the beam, after one time between collisions, and by about 0.4% after \
             two."
                .to_string(),
        ],
    };
    result.judge_the_cells();
    Ok(result)
}
