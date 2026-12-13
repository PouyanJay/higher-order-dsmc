//! Test 15: the same collisions, side by side.
//!
//! One cell of Maxwell molecules, so large that it is the whole gas, taken
//! through steps of one collision fraction with the collisions of every
//! round of H-DSMC made at once on several processors
//! ([`hdsmc::SideBySide`]). Measured: the time that a step takes, against
//! the number of processors.
//!
//! Against, two things. The first is a step of Bird's scheme on one
//! processor of the same machine, with its pairs made one after another,
//! since a later pair may hold a particle of an earlier one. The second is
//! the best that Bird's scheme does on the same processors
//! ([`baselines::BirdInBatches`]): most of its pairs hold no particle of
//! an earlier pair, so the pairs of a step can be sorted into a handful of
//! batches of which no particle is in two pairs, and the pairs of a batch
//! made at once.
//!
//! This is the one test whose numbers a seed does not fix: they are times,
//! and belong to the machine and the moment. The gas is fixed by the seed
//! as in every test, and the test looks that it is the same after its
//! steps on every number of processors.

use crate::method::Method;
use crate::request::{Request, Settings};
#[cfg(target_arch = "wasm32")]
use crate::result::TestResult;

/// The name of the test in the article.
pub const TITLE: &str = "The same collisions, side by side";

/// The gas of the test.
pub const GAS: &str = "Maxwell molecules";

/// The numbers of processors, unless the request says otherwise.
pub const PROCESSORS: [usize; 4] = [1, 2, 4, 8];

/// The most numbers of processors that a request asks for, and the most
/// processors.
const MOST_PROCESSORS: usize = 256;

/// What the test runs with, unless the request says otherwise.
pub fn settings() -> Settings {
    Settings {
        particles: 4_000_000,
        runs: 3,
        seed: 1,
        collision_fractions: vec![0.3],
        // H-DSMC of the first order is Nanbu's scheme: its one round
        // holds all of its collisions.
        methods: vec![
            Method::Bird,
            Method::BirdInBatches,
            Method::HDsmc(1),
            Method::HDsmc(2),
            Method::HDsmc(3),
        ],
        time: 6.0,
        // There is no beam.
        beam_share: 0.1,
        beam_speed: 4.0,
    }
}

/// The request of the test, with nothing left out.
pub fn request() -> Request {
    Request {
        processors: Some(PROCESSORS.to_vec()),
        ..settings().as_request(15)
    }
}

/// The numbers of processors that a request asks for.
fn processors_of(request: &Request) -> Result<Vec<usize>, String> {
    let processors = request
        .processors
        .clone()
        .unwrap_or_else(|| PROCESSORS.to_vec());
    let in_range = |&processors: &usize| (1..=MOST_PROCESSORS).contains(&processors);
    if processors.is_empty() || !processors.iter().all(in_range) {
        return Err(format!(
            "the processors must be between 1 and {MOST_PROCESSORS}, and one number at the least"
        ));
    }
    if !processors.windows(2).all(|two| two[0] < two[1]) {
        return Err("the numbers of processors must rise, and none be given twice".to_string());
    }
    Ok(processors)
}

/// A test that measures time is not run in a browser, which gives a page
/// one thread and no clock of this kind.
#[cfg(target_arch = "wasm32")]
pub fn run(request: &Request) -> Result<TestResult, String> {
    request.settings(settings())?;
    processors_of(request)?;
    Err("Test 15 times a step on the processors of a machine, and is run ahead of time".to_string())
}

#[cfg(not(target_arch = "wasm32"))]
pub use on_a_machine::run;

#[cfg(not(target_arch = "wasm32"))]
mod on_a_machine {
    use std::collections::BTreeMap;
    use std::time::Instant;

    use baselines::{BirdInBatches, Remainder};
    use hdsmc::gas::MaxwellMolecules;
    use hdsmc::probabilities::Series;
    use hdsmc::random::Rng;
    use hdsmc::step::{Cell, CollisionStep, Report};
    use hdsmc::vector::Vector;
    use hdsmc::{Carry, HDsmc, SideBySide, Tally};

    use super::{GAS, TITLE, processors_of, settings};
    use crate::gas::{bring_to_rest_at_unit_temperature, gas_at_rest};
    use crate::method::{Method, Scheme};
    use crate::request::{Request, stream, stream_of};
    use crate::result::{Counted, Curve, Line, Measured, Point, TestResult};

    const QUANTITY: &str = "the time of a step, in milliseconds";

    /// The first steps of a cell make room for what a step keeps, and are
    /// not timed.
    const STEPS_TO_BEGIN: usize = 2;

    /// A step whose collisions are made on several processors, with what
    /// it keeps for the cell of the test.
    enum AtOnce {
        /// H-DSMC: the collisions of a round at once.
        Rounds(Box<SideBySide<Series>>, Carry),
        /// Bird's scheme: the pairs of a batch at once.
        Batches(Box<BirdInBatches>, Remainder),
    }

    impl AtOnce {
        /// The step of `method` on `processors` processors. Nothing for a
        /// method that has no such step.
        fn of(method: Method, processors: usize) -> Option<Self> {
            match method {
                Method::HDsmc(order) => Some(Self::Rounds(
                    Box::new(SideBySide::of_order(order).on(processors)),
                    Carry::default(),
                )),
                Method::BirdInBatches => Some(Self::Batches(
                    Box::new(BirdInBatches::new().on(processors)),
                    Remainder::default(),
                )),
                Method::Bird | Method::Nanbu | Method::ExactWeights | Method::TimeRelaxed(_) => {
                    None
                }
            }
        }

        fn collide(
            &mut self,
            velocities: &mut [Vector],
            zeta: f64,
            gas: &MaxwellMolecules,
            rng: &mut Rng,
        ) -> Result<Report, String> {
            let cell = Cell::new(velocities, velocities.len() as f64, 1.0);
            match self {
                Self::Rounds(step, memory) => step.collide(cell, memory, zeta, gas, rng),
                Self::Batches(step, memory) => step.collide(cell, memory, zeta, gas, rng),
            }
            .map_err(|refused| refused.to_string())
        }

        /// Whether the last step shared out its collisions, and did not
        /// hand its cell to the step that makes them one by one.
        fn shared_out(&self) -> bool {
            match self {
                Self::Rounds(step, _) => step.was_side_by_side(),
                Self::Batches(step, _) => step.was_in_batches(),
            }
        }

        /// The batches of the last step of Bird's scheme.
        fn batches(&self) -> Option<usize> {
            match self {
                Self::Rounds(..) => None,
                Self::Batches(step, _) => Some(step.batches().len()),
            }
        }
    }

    /// What a method did in one run on one number of processors.
    struct Timed {
        /// The time of a step, in milliseconds: the median of the steps
        /// that are timed.
        of_a_step: f64,
        /// The pairs of a step, for each particle.
        pairs: f64,
        /// The gas after the steps.
        gas: Vec<Vector>,
    }

    /// Takes a gas through its steps and times each.
    fn time_the_steps(
        start: &[Vector],
        steps: usize,
        tally: &mut Tally,
        mut step: impl FnMut(&mut [Vector]) -> Result<Report, String>,
    ) -> Result<Timed, String> {
        let mut gas = start.to_vec();
        let mut times = Vec::with_capacity(steps);
        let mut pairs = 0;
        for at in 0..steps {
            let started = Instant::now();
            let report = step(&mut gas)?;
            let taken = started.elapsed().as_secs_f64() * 1e3;
            if at >= STEPS_TO_BEGIN {
                times.push(taken);
            }
            pairs += report.collisions;
            tally.add(&report);
        }
        times.sort_by(f64::total_cmp);
        let middle = times.len() / 2;
        let of_a_step = if times.len() % 2 == 1 {
            times[middle]
        } else {
            0.5 * (times[middle - 1] + times[middle])
        };
        Ok(Timed {
            of_a_step,
            pairs: pairs as f64 / (steps * start.len()) as f64,
            gas,
        })
    }

    /// Of the pairs of one step of Bird's scheme, the share that hold a
    /// particle of an earlier pair of the step.
    fn share_of_the_pairs_that_wait(particles: usize, zeta: f64, rng: &mut Rng) -> f64 {
        let pairs = (particles as f64 * zeta / 2.0).round() as usize;
        let mut held = vec![false; particles];
        let mut waiting = 0_usize;
        for _ in 0..pairs {
            let first = rng.below(particles as u64) as usize;
            let mut second = rng.below(particles as u64 - 1) as usize;
            if second >= first {
                second += 1;
            }
            waiting += usize::from(held[first] || held[second]);
            held[first] = true;
            held[second] = true;
        }
        waiting as f64 / pairs.max(1) as f64
    }

    pub fn run(request: &Request) -> Result<TestResult, String> {
        let settings = request.settings(settings())?;
        let processors = processors_of(request)?;
        let gas = MaxwellMolecules::new(1.0);
        let volume = settings.particles as f64;

        let cases = settings.cases();
        for &(method, _) in &cases {
            if method != Method::Bird && AtOnce::of(method, 1).is_none() {
                return Err(format!(
                    "Test 15 is of Bird's scheme, as it is and with its pairs in batches, and \
                     of H-DSMC, hdsmc-1 being Nanbu's scheme: {method} has no step with its \
                     collisions made side by side"
                ));
            }
        }
        let steps_of = |zeta: f64| (settings.time / zeta).round() as usize;
        for &zeta in &settings.collision_fractions {
            if steps_of(zeta) <= STEPS_TO_BEGIN {
                return Err(format!(
                    "the time is {} steps of {zeta} long: the first {STEPS_TO_BEGIN} are not \
                     timed, and one more is needed at the least",
                    steps_of(zeta)
                ));
            }
            if steps_of(zeta) > 10_000 {
                return Err(format!(
                    "the time is {} steps of {zeta} long: 10 000 at the most",
                    steps_of(zeta)
                ));
            }
        }

        // For each case and number of processors, the time of a step in
        // each run. Bird's scheme as it is has one processor.
        let mut times: Vec<Vec<Vec<f64>>> = cases
            .iter()
            .map(|&(method, _)| {
                let numbers = if method == Method::Bird {
                    1
                } else {
                    processors.len()
                };
                vec![Vec::with_capacity(settings.runs); numbers]
            })
            .collect();
        let mut pairs = vec![0.0; cases.len()];
        let mut tallies = vec![Tally::new(); cases.len()];
        // For each step, the time of Bird's scheme in each run: it is
        // timed whether it is asked for or not, since the others are held
        // against it. And for each case of H-DSMC the time with the
        // collisions made one by one, and for each of Bird's scheme in
        // batches the most batches of a step.
        let mut of_bird: Vec<Vec<f64>> =
            vec![Vec::with_capacity(settings.runs); settings.collision_fractions.len()];
        let mut one_by_one: Vec<Vec<f64>> = vec![Vec::new(); cases.len()];
        let mut batches = vec![0_usize; cases.len()];

        for seed in settings.seeds() {
            let mut start =
                gas_at_rest(settings.particles, [2.2, 0.4, 0.4], &mut stream(seed, &[0]));
            bring_to_rest_at_unit_temperature(&mut start);

            for (at, &zeta) in settings.collision_fractions.iter().enumerate() {
                let mut rng = stream_of(seed, Method::Bird, zeta, 0);
                let mut scheme = Scheme::new(Method::Bird, zeta);
                let mut tally = Tally::new();
                let timed = time_the_steps(&start, steps_of(zeta), &mut tally, |gas_now| {
                    scheme
                        .collide(gas_now, zeta, &gas, &mut rng)
                        .map_err(|refused| refused.to_string())
                })?;
                of_bird[at].push(timed.of_a_step);
                if let Some(case) = cases.iter().position(|&case| case == (Method::Bird, zeta)) {
                    times[case][0].push(timed.of_a_step);
                    pairs[case] += timed.pairs;
                    tallies[case].add_tally(&tally);
                }
            }

            for (case, &(method, zeta)) in cases.iter().enumerate() {
                if method == Method::Bird {
                    continue;
                }
                let steps = steps_of(zeta);

                // H-DSMC with its collisions made one by one, as in the
                // other tests.
                if let Method::HDsmc(order) = method {
                    let mut rng = stream_of(seed, method, zeta, 0);
                    let mut step = HDsmc::of_order(order);
                    let mut memory = Carry::default();
                    let timed = time_the_steps(&start, steps, &mut Tally::new(), |gas_now| {
                        let cell = Cell::new(gas_now, volume, 1.0);
                        step.collide(cell, &mut memory, zeta, &gas, &mut rng)
                            .map_err(|refused| refused.to_string())
                    })?;
                    one_by_one[case].push(timed.of_a_step);
                }

                // And at once, on each number of processors.
                let mut on_the_first: Option<Vec<Vector>> = None;
                for (number, &on) in processors.iter().enumerate() {
                    let mut rng = stream_of(seed, method, zeta, 1);
                    let mut step = AtOnce::of(method, on).expect("the method has such a step");
                    let mut tally = Tally::new();
                    let timed = time_the_steps(&start, steps, &mut tally, |gas_now| {
                        let report = step.collide(gas_now, zeta, &gas, &mut rng)?;
                        if let Some(of_the_step) = step.batches() {
                            batches[case] = batches[case].max(of_the_step);
                        }
                        Ok(report)
                    })?;
                    if !step.shared_out() {
                        return Err(format!(
                            "a cell of {} particles is too small for its collisions to be shared \
                             out: {} at the least",
                            settings.particles,
                            SideBySide::<Series>::SMALLEST_CELL
                        ));
                    }
                    times[case][number].push(timed.of_a_step);
                    match &on_the_first {
                        None => {
                            pairs[case] += timed.pairs;
                            tallies[case].add_tally(&tally);
                            on_the_first = Some(timed.gas);
                        }
                        Some(gas_on_the_first) => {
                            if *gas_on_the_first != timed.gas {
                                return Err(format!(
                                    "{} at a step of {zeta}: the gas on {on} processors is not \
                                     the gas on {}",
                                    method.label(),
                                    processors[0]
                                ));
                            }
                        }
                    }
                }
            }
        }

        let mean = |samples: &[f64]| samples.iter().sum::<f64>() / samples.len() as f64;
        let several_steps = settings.collision_fractions.len() > 1;
        let across = vec![
            processors[0] as f64,
            processors[processors.len() - 1] as f64,
        ];
        let mut curves = Vec::new();
        let mut lines = Vec::new();
        let mut notes = Vec::new();
        for (case, &(method, zeta)) in cases.iter().enumerate() {
            let at = settings
                .collision_fractions
                .iter()
                .position(|&of| of == zeta)
                .expect("the step of a case is one of the steps");
            let bird = &of_bird[at];
            let numbers: &[usize] = if method == Method::Bird {
                &[1]
            } else {
                &processors
            };
            let on_one = mean(&times[case][0]) * numbers[0] as f64;
            let points = numbers
                .iter()
                .enumerate()
                .map(|(number, &on)| {
                    let measured = &times[case][number];
                    let off: Vec<f64> = measured.iter().zip(bird).map(|(m, b)| m - b).collect();
                    Point {
                        x: on as f64,
                        quantity: None,
                        measured: Measured::of(measured),
                        exact: mean(bird),
                        predicted: Some(on_one / on as f64),
                        off: Measured::of(&off),
                        pairs_for_each_particle: Some(pairs[case] / settings.runs as f64),
                    }
                })
                .collect();
            let label = if several_steps {
                format!("{}, at a step of {zeta}", method.label())
            } else {
                method.label()
            };
            curves.push(Curve {
                quantity: QUANTITY.to_string(),
                method,
                label,
                collision_fraction: Some(zeta),
                longest_step: method.longest_step(),
                points,
                counted: Counted::from(&tallies[case]),
            });

            if !one_by_one[case].is_empty() {
                lines.push(Line {
                    name: "the same method with its collisions made one by one, on one processor"
                        .to_string(),
                    quantity: None,
                    method: Some(method),
                    collision_fraction: Some(zeta),
                    y: vec![mean(&one_by_one[case]); 2],
                    x: across.clone(),
                });
            }
            if method == Method::BirdInBatches {
                notes.push(format!(
                    "At a step of {zeta} the pairs of a step of Bird's scheme fell into {} \
                     batches at the most.",
                    batches[case]
                ));
            }
        }
        for (at, &zeta) in settings.collision_fractions.iter().enumerate() {
            lines.push(Line {
                name: "a step of Bird's scheme, on one processor".to_string(),
                quantity: None,
                method: Some(Method::Bird),
                collision_fraction: Some(zeta),
                y: vec![mean(&of_bird[at]); 2],
                x: across.clone(),
            });
            let waiting = share_of_the_pairs_that_wait(
                settings.particles,
                zeta,
                &mut stream(settings.seed, &[15, at as u64]),
            );
            notes.push(format!(
                "Of the pairs of a step of Bird's scheme at a step of {zeta}, {:.1}% hold a \
                 particle of an earlier pair of the step and wait for it. In a round of H-DSMC \
                 no pair waits for another.",
                100.0 * waiting
            ));
        }

        let of_the_machine = std::thread::available_parallelism().map_or(1, usize::from);
        let steps = steps_of(settings.collision_fractions[0]);
        let mut result = TestResult {
            test: 15,
            title: TITLE.to_string(),
            gas: GAS.to_string(),
            version: env!("CARGO_PKG_VERSION").to_string(),
            x: "the processors that the collisions of a step are made on".to_string(),
            particles: settings.particles,
            seeds: settings.seeds(),
            parameters: BTreeMap::from([
                ("steps".to_string(), steps as f64),
                ("steps_not_timed".to_string(), STEPS_TO_BEGIN as f64),
                (
                    "processors_of_the_machine".to_string(),
                    of_the_machine as f64,
                ),
                ("temperature_along_x".to_string(), 2.2),
                ("temperature_across".to_string(), 0.4),
            ]),
            curves,
            lines,
            cells_large_enough: true,
            notes: vec![
                "The times are of the machine that the test was run on, at the time of the run: \
                 this is the one test whose numbers a seed does not fix. The time of a step is \
                 the median of the steps of a run after its first two, which make room for what \
                 a step keeps."
                    .to_string(),
                format!(
                    "The machine has {of_the_machine} processors. A number of processors above \
                     that is so many threads on those {of_the_machine}."
                ),
                "The gas is fixed by the seed: after its steps it was the same, to the last \
                 digit, on every number of processors."
                    .to_string(),
                "exact is the time of a step of Bird's scheme on one processor of the same \
                 machine, with its pairs made one after another; off is the time of the method \
                 less that, run by run."
                    .to_string(),
                "predicted is the time on the fewest processors, shared out evenly over the \
                 number of the point: what a step would take if every part of it were shared \
                 out and no processor waited for another."
                    .to_string(),
                "H-DSMC of the first order is Nanbu's scheme: its one round holds all of its \
                 collisions, and they too are made side by side."
                    .to_string(),
                "The collisions of H-DSMC are made by the step SideBySide of the solver, which \
                 picks the pairs of a round together. The lines give the time of the step of \
                 the other tests, which makes its collisions one by one."
                    .to_string(),
                "Bird's scheme with its pairs in batches is Bird's scheme on several \
                 processors: the pairs of a step are drawn, sorted so that no particle is in \
                 two pairs of a batch, and the pairs of a batch made at once. The sorting is \
                 done by one processor."
                    .to_string(),
            ],
        };
        result.notes.extend(notes);
        result.judge_the_cells();
        Ok(result)
    }
}
