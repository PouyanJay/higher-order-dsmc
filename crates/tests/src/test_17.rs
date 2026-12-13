//! Test 17: the time relaxed Monte Carlo method beside H-DSMC.
//!
//! The second of the tests beyond the article (the build plan, Section
//! 10, step 9). The time relaxed method of Pareschi and Russo
//! ([`baselines::time_relaxed`]) is the nearest relative of H-DSMC: it
//! has the exact weights of the groups up to its order, and a gas in
//! equilibrium in the place of all the groups above. It takes a step of
//! any length, and at a long step it replaces nearly every particle and
//! makes next to no collisions. What is asked: at the same step, and at
//! the same cost, which is nearer.
//!
//! The request says which of two runs is made, with `like_test`.
//!
//! **In one cell** (`like_test` 3, and what is run if the request says
//! nothing). The relaxation of Test 3, the BKW solution from where it is
//! farthest from equilibrium, followed to one time with steps from a
//! tenth of a mean collision time to five. Measured at that time, against
//! the step: the fourth moment of the speed and the share of the
//! particles faster than 3.5 thermal speeds, each against the exact
//! solution; and what the steps cost, the pairs put to the acceptance
//! test and the particles replaced, for each particle in a mean
//! collision time.
//!
//! **Between two planes** (`like_test` 5). The sheared gas of Test 5 at
//! the same steps, made by the code of that test: the viscosity over that
//! of the theory of Chapman and Enskog.
//!
//! # What a method is to give
//!
//! The distance of the fourth moment from the 15 of a gas in equilibrium
//! falls at a third of the collision rate, and a stress at half of it.
//! One step of H-DSMC of the order `m` leaves the terms up to `m` of the
//! series of `e^{-x}` of such a quantity, with `x` the step in relaxation
//! times of it. One step of the time relaxed method of the order `m`
//! leaves `(1 - τ) Σ_{k ≤ m} c_k τ^k` with `τ = 1 - e^{-ζ}`
//! ([`crate::exact::left_by_the_time_relaxed_scheme`]): the terms that it
//! keeps of the Wild sum, and nothing of the rest, which it has put in
//! equilibrium. It always leaves too little: the gas comes to rest too
//! soon.
//!
//! Between the planes a cell has some hundreds of particles and not a
//! million, and there the time relaxed method leaves a little more of a
//! stress than its scheme says: the particles that it replaces keep
//! their momentum together, and with it one part of the stress of the
//! cell in as many as the cell has particles
//! ([`crate::exact::kept_by_the_particles_replaced`]). At a short step
//! that is not small beside what the step is to take away, and it is
//! counted in what the method is to give.
//!
//! A step of Bird's scheme, of Nanbu's and of H-DSMC puts `ζ/2` pairs to
//! the test for each particle: half a pair for each particle in a mean
//! collision time, at any step. The time relaxed method of the order 2
//! puts `A_1/2 + 3 A_2/4` to it and replaces the share `τ³`
//! ([`baselines::TimeRelaxed::pairs_for_each_particle`]).

use std::collections::BTreeMap;

use baselines::TimeRelaxed;
use hdsmc::Tally;
use hdsmc::gas::MaxwellMolecules;
use hdsmc::math::exp;

use crate::exact::{Bkw, power};
use crate::flow::{coefficient_at, viscosity_in_cells};
use crate::gas::{bkw_gas, bring_to_rest_at_unit_temperature, fourth_moment_and_share_beyond};
use crate::method::{Method, Scheme};
use crate::request::{Flow, Request, Settings, stream, stream_of};
use crate::result::{Counted, Curve, Measured, Point, TestResult};
use crate::test_3::{FAST, FAST_PARTICLES, FOURTH_MOMENT};
use crate::test_5;

pub const TITLE: &str = "The time relaxed Monte Carlo method beside H-DSMC";
pub const GAS: &str = "Maxwell molecules";

/// The tests whose runs this one makes.
pub const RUNS: [u32; 2] = [3, 5];

/// The run that is made if the request names none.
pub const RUN: u32 = 3;

pub(crate) const PAIRS: &str =
    "the pairs put to the acceptance test, for each particle in a mean collision time";
pub(crate) const REPLACED: &str = "the particles replaced by particles of a gas in equilibrium, for each particle in a mean \
     collision time";

/// The steps: from a tenth of a mean collision time to five.
pub fn steps() -> Vec<f64> {
    vec![0.1, 0.25, 0.5, 1.0, 2.5, 5.0]
}

/// The methods between two planes: the four of every comparison, and the
/// time relaxed method of the first three orders.
pub fn methods_of_the_flow() -> Vec<Method> {
    let mut methods = crate::request::methods_of_every_comparison();
    methods.extend([1, 2, 3].map(Method::TimeRelaxed));
    methods
}

/// The methods in one cell: those of the flow, and the exact weights.
pub fn methods() -> Vec<Method> {
    let mut methods = methods_of_the_flow();
    methods.insert(4, Method::ExactWeights);
    methods
}

/// What the test runs with in one cell, unless the request says
/// otherwise. The time is the one at which the gas is looked at, and
/// every step is to divide it.
pub fn settings() -> Settings {
    Settings {
        particles: 1_000_000,
        runs: 32,
        seed: 1,
        collision_fractions: steps(),
        methods: methods(),
        time: 5.0,
        // There is no beam in this test.
        beam_share: 0.1,
        beam_speed: 4.0,
    }
}

/// What the test runs with between two planes, unless the request says
/// otherwise: the sheared gas of Test 5, without its shear wave, which
/// is looked at once in a mean collision time and has no such look at a
/// step of five.
pub fn settings_of_the_flow() -> Flow {
    Flow {
        collision_fractions: steps(),
        methods: methods_of_the_flow(),
        wave_runs: 0,
        ..test_5::settings()
    }
}

/// The run that a request asks for.
pub(crate) fn like(request: &Request) -> Result<u32, String> {
    let like = request.like_test.unwrap_or(RUN);
    if RUNS.contains(&like) {
        Ok(like)
    } else {
        Err(format!(
            "Test 17 makes the run of Test 3 or of Test 5, and not of Test {like}"
        ))
    }
}

/// The request of the test as it stands.
pub fn request() -> Request {
    Request {
        like_test: Some(RUN),
        ..settings().as_request(17)
    }
}

pub fn run(request: &Request) -> Result<TestResult, String> {
    if like(request)? == 5 {
        let mut result = test_5::run_with(request, settings_of_the_flow())?;
        result.test = 17;
        result.title = format!("{TITLE}: the viscosity of a gas sheared between two walls");
        result.parameters.insert("like_test".to_string(), 5.0);
        result.notes.insert(
            0,
            "This is the sheared gas of Test 5, made by the code of that test, with the time \
             relaxed method of the first three orders among the methods and at steps of up to \
             five mean collision times. What the time relaxed method is to give is the \
             viscosity of its step, with what its step leaves of a stress."
                .to_string(),
        );
        let parameter = |name: &str| result.parameters.get(name).copied();
        if let (Some(particles), Some(step), Some(stress)) = (
            parameter("particles_of_a_cell"),
            parameter("time_step_of_unit_collision_fraction"),
            parameter("time_of_the_stress"),
        ) {
            let (first, zeta) = (Method::TimeRelaxed(1), 0.1);
            let x = zeta * step / stress;
            let raised = viscosity_in_cells(first, x, zeta, particles)
                / coefficient_at(first, x, zeta)
                - 1.0;
            result.notes.insert(
                1,
                format!(
                    "The time relaxed method keeps the momentum of a cell by giving the \
                     particles that it replaces, together, the momentum that they had. So \
                     what their mean velocity carries of the stress is not replaced: one part \
                     in {particles:.0} of the stress of a cell of {particles:.0} particles, in \
                     every step that replaces a particle of it. That is counted in what the \
                     method is to give. It is nothing in the one cell of a million particles \
                     of this test's other run, and at a step of the collision fraction {zeta} \
                     it raises the viscosity here by {:.1}% for the first order.",
                    100.0 * raised
                ),
            );
        }
        result.notes.push(
            "The width of the cells and the rate of shear are said above to be the same in \
             every run. That is so among gases of nearly the same viscosity. The width of the \
             cells adds the same viscosity to every gas, which is a larger share of that of a \
             less viscous one, and a less viscous gas is thinned less by the shear, with the \
             square of its viscosity. Both raise the viscosity of the time relaxed method over \
             that of Bird's scheme, by less than either of the two shares named above."
                .to_string(),
        );
        return Ok(result);
    }
    in_one_cell(request)
}

/// What one run of one method at one step measured.
struct Looked {
    fourth: f64,
    fast: f64,
    tally: Tally,
}

fn in_one_cell(request: &Request) -> Result<TestResult, String> {
    let settings = request.settings(settings())?;
    let gas = MaxwellMolecules::new(1.0);
    let bkw = Bkw::from_the_farthest();
    let cases = settings.cases();
    let steps_of = |zeta: f64| (settings.time / zeta).round() as usize;
    for &zeta in &settings.collision_fractions {
        let steps = steps_of(zeta);
        if steps == 0 || (steps as f64 * zeta - settings.time).abs() > 1e-9 * settings.time {
            return Err(format!(
                "the time, {}, is not a whole number of steps of {zeta}",
                settings.time
            ));
        }
    }

    // The runs, several at once where the machine has the processors: a
    // run is known by its seed alone, so the result is the same.
    let one_run = |&seed: &u64| -> Result<Vec<Looked>, String> {
        let mut start = bkw_gas(
            settings.particles,
            bkw.k_at_the_start,
            &mut stream(seed, &[0]),
        );
        bring_to_rest_at_unit_temperature(&mut start);
        cases
            .iter()
            .map(|&(method, zeta)| {
                let mut rng = stream_of(seed, method, zeta, 0);
                let mut velocities = start.clone();
                let mut scheme = Scheme::new(method, zeta);
                let mut tally = Tally::new();
                for _ in 0..steps_of(zeta) {
                    let report = scheme
                        .collide(&mut velocities, zeta, &gas, &mut rng)
                        .map_err(|refused| refused.to_string())?;
                    tally.add(&report);
                }
                let (fourth, fast) = fourth_moment_and_share_beyond(&velocities, FAST);
                Ok(Looked {
                    fourth,
                    fast,
                    tally,
                })
            })
            .collect()
    };
    let mut looked: Vec<Vec<Looked>> = cases.iter().map(|_| Vec::new()).collect();
    for run in crate::parallel::map(&settings.seeds(), one_run) {
        for (case, of_the_run) in run?.into_iter().enumerate() {
            looked[case].push(of_the_run);
        }
    }

    let exact_fourth = bkw.fourth_moment(settings.time);
    let exact_fast = bkw.share_beyond(FAST, settings.time);
    let distance_at_the_start = 15.0 - bkw.fourth_moment(0.0);
    let in_a_collision_time = settings.particles as f64 * settings.time;

    // What each quantity is, of one run of a method at a step: what was
    // measured, the exact answer, and what the method is to give.
    type Of = fn(&Looked, f64) -> f64;
    let quantities: [(&str, Of); 4] = [
        (FOURTH_MOMENT, |looked, _| looked.fourth),
        (FAST_PARTICLES, |looked, _| looked.fast),
        (PAIRS, |looked, all| looked.tally.collisions as f64 / all),
        (REPLACED, |looked, all| looked.tally.replaced as f64 / all),
    ];
    let mut curves = Vec::new();
    for (which, &(quantity, of)) in quantities.iter().enumerate() {
        for &method in &settings.methods {
            let mut tally = Tally::new();
            let mut points = Vec::new();
            for (case, &(of_case, zeta)) in cases.iter().enumerate() {
                if of_case != method {
                    continue;
                }
                looked[case]
                    .iter()
                    .for_each(|looked| tally.add_tally(&looked.tally));
                let samples: Vec<f64> = looked[case]
                    .iter()
                    .map(|looked| of(looked, in_a_collision_time))
                    .collect();
                let relaxed = match method {
                    Method::TimeRelaxed(order) => Some(TimeRelaxed::of_order(order)),
                    _ => None,
                };
                let (exact, predicted) = match which {
                    0 => (
                        exact_fourth,
                        Some(
                            15.0 - distance_at_the_start
                                * power(method.leaves_at(zeta / 3.0, zeta), steps_of(zeta)),
                        ),
                    ),
                    1 => (exact_fast, method.order().is_none().then_some(exact_fast)),
                    // Half a pair for each particle in a mean collision
                    // time, by Eq. (33), is what the cost is held
                    // against.
                    2 => (
                        0.5,
                        Some(match &relaxed {
                            Some(scheme) => scheme.pairs_for_each_particle(zeta) / zeta,
                            None => 0.5,
                        }),
                    ),
                    _ => (
                        0.0,
                        Some(match &relaxed {
                            Some(scheme) => scheme.shares(zeta)[scheme.order() + 1] / zeta,
                            None => 0.0,
                        }),
                    ),
                };
                let off: Vec<f64> = samples.iter().map(|sample| sample - exact).collect();
                points.push(Point {
                    x: zeta,
                    quantity: None,
                    measured: Measured::of(&samples),
                    exact,
                    predicted,
                    off: Measured::of(&off),
                    pairs_for_each_particle: None,
                });
            }
            if points.is_empty() {
                continue;
            }
            curves.push(Curve {
                quantity: quantity.to_string(),
                method,
                label: method.label(),
                collision_fraction: None,
                longest_step: method.longest_step(),
                points,
                counted: Counted::from(&tally),
            });
        }
    }

    let left_at_the_end = exp(-settings.time / 3.0);
    let mut result = TestResult {
        test: 17,
        title: TITLE.to_string(),
        gas: GAS.to_string(),
        version: env!("CARGO_PKG_VERSION").to_string(),
        x: "the collision fraction of a step, which is its length in mean collision times"
            .to_string(),
        particles: settings.particles,
        seeds: settings.seeds(),
        parameters: BTreeMap::from([
            ("like_test".to_string(), 3.0),
            ("time".to_string(), settings.time),
            ("k_at_the_start".to_string(), bkw.k_at_the_start),
            ("fast_beyond".to_string(), FAST),
            ("fourth_moment_in_equilibrium".to_string(), 15.0),
            (
                "fourth_moment_at_the_start".to_string(),
                bkw.fourth_moment(0.0),
            ),
            (
                "fast_particles_in_equilibrium".to_string(),
                crate::exact::share_of_a_maxwellian_beyond(FAST),
            ),
            (
                "fast_particles_at_the_start".to_string(),
                bkw.share_beyond(FAST, 0.0),
            ),
        ]),
        curves,
        lines: Vec::new(),
        cells_large_enough: true,
        notes: vec![
            format!(
                "This is the relaxation of Test 3, looked at once, at the time {} in mean \
                 collision times, after steps of each length. The exact fourth moment is \
                 {exact_fourth:.6} there, with {:.4} of its distance from equilibrium left, \
                 and the exact share of fast particles {exact_fast:.6e}.",
                settings.time, left_at_the_end
            ),
            "The error of a method at a step is what it measured less the exact answer: the \
             field named off. What the time relaxed method is to give for the fourth moment is \
             what the terms that it keeps of the Wild sum leave of the distance from \
             equilibrium, step after step."
                .to_string(),
            "The cost is in two parts: the pairs put to the acceptance test, of which Bird's \
             scheme, Nanbu's and H-DSMC make half a pair for each particle in a mean \
             collision time at any step, and the particles that the time relaxed method \
             replaces, each a draw of three normal numbers."
                .to_string(),
        ],
    };
    result.judge_the_cells();
    Ok(result)
}
