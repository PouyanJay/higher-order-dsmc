//! Test 19: a plasma coming to rest.
//!
//! The last of the tests beyond the article (the build plan, Section 10,
//! step 11). It asks whether H-DSMC carries over to charged particles, and
//! what it is worth there. The note `charged-particles.md` has the answer
//! on paper, and this test measures it.
//!
//! Charged particles of one kind, in one cell, at rest, hotter along one
//! axis than across it. Their collisions bring the three temperatures
//! together, and what is measured is how much of the difference is left
//! at the time of the test.
//!
//! The schemes of plasma physics keep a pair together for a time `ε` and
//! turn it once. That is a gas of its own, the gas of the time `ε`
//! ([`hdsmc::charged`]), and every collision step takes it. Each method
//! is run on it at the longest step that it takes:
//!
//! - Nanbu's scheme at a collision fraction of one, a step of `ε`, where
//!   every particle is in one pair. It is the scheme of Takizuka and Abe
//!   and of Nanbu, and the first order of H-DSMC at its longest step.
//! - H-DSMC of the order `m` at a collision fraction of `2 / (m + 1)`.
//! - Bird's scheme, which has no error of the step in one cell, at a
//!   collision fraction of one.
//!
//! So at one `ε` every method makes as many collisions in the time of the
//! test, one for each particle in a time `ε`: the methods are compared at
//! the same cost. The `x` of a curve is `ε`, and the field of the request
//! that holds the collision fractions of the other tests holds the times
//! `ε` of this one.
//!
//! Each method is run with each of the four ways of drawing the angle of
//! a collision ([`Turn`]).
//!
//! # What it is held against
//!
//! No formula gives what the plasma leaves at the time of the test. It is
//! held against a number made ahead of time, [`LEFT_BY_THE_PLASMA`], with
//! the error [`ITS_ERROR`]: the build plan says how it was made. The
//! number is for the time and the start of the test as they stand, and a
//! request that asks for another time is refused.
//!
//! Two things are exact, and are in the result. The lines: how far the
//! gas of the time `ε` is under the plasma in the rate at which the
//! difference falls at the start, for each way of drawing the angle, by
//! the sums of [`HotterAlongOneAxis`]. And, for Nanbu's scheme, what one
//! step leaves of the difference, which the first step of the particles
//! is held to.

use std::collections::BTreeMap;

use hdsmc::charged::{ChargedParticles, Turn};
use hdsmc::math::ln;
use hdsmc::tally::Tally;

use crate::exact::HotterAlongOneAxis;
use crate::gas::{anisotropy, bring_to_rest_at_unit_temperature, gas_at_rest};
use crate::method::{Method, Scheme};
use crate::request::{Request, Settings, stream, stream_of};
use crate::result::{Counted, Curve, Line, Measured, Point, TestResult};

pub const TITLE: &str = "A plasma coming to rest";
pub const GAS: &str = "Charged particles of one kind";

/// The time of the test. The unit of time is the one in which a small
/// difference of the temperatures of the plasma falls at the rate one,
/// at the temperature one.
pub const TIME: f64 = 1.0;

/// The strength `Γ` with which the particles deflect one another, in the
/// units of the test: `10 sqrt(π)`, which makes that rate one.
pub const STRENGTH: f64 = 17.724_538_509_055_16;

/// The temperatures at the start, along the hot axis and across it. The
/// mean of the three is one.
pub const TEMPERATURES: [f64; 2] = [1.4, 0.8];

/// What the plasma leaves of the difference of the temperatures at the
/// time of the test, and the error of that number.
pub const LEFT_BY_THE_PLASMA: f64 = 0.4111;
pub const ITS_ERROR: f64 = 0.0004;

/// The ways of drawing the angle of a collision.
pub const TURNS: [Turn; 4] = [
    Turn::TakizukaAbe,
    Turn::Nanbu,
    Turn::OneAngle,
    Turn::ForTheStress,
];

pub(crate) const ONE_STEP: &str = "what one step leaves of the difference of the temperatures";
pub(crate) const AT_THE_TIME: &str =
    "what is left of the difference of the temperatures at the time";
pub(crate) const UNDER_THE_PLASMA: &str =
    "how far the gas of the time is under the plasma, in the rate at the start";

/// How many times the longest of the times `ε` is halved for the lines.
const HALVINGS: usize = 10;

/// The times `ε` for which a pair is kept: the time of the test over 10,
/// 20, 40 and 80.
pub fn times() -> Vec<f64> {
    [10, 20, 40, 80]
        .iter()
        .map(|&pairings| TIME / pairings as f64)
        .collect()
}

/// The methods: Nanbu's scheme, which is here the scheme of plasma
/// physics, Bird's, and H-DSMC of the second and third orders.
pub fn methods() -> Vec<Method> {
    vec![
        Method::Nanbu,
        Method::Bird,
        Method::HDsmc(2),
        Method::HDsmc(3),
    ]
}

/// What the test runs with, unless the request says otherwise.
pub fn settings() -> Settings {
    Settings {
        particles: 10_000,
        runs: 16,
        seed: 1,
        collision_fractions: times(),
        methods: methods(),
        time: TIME,
        // There is no beam in this test.
        beam_share: 0.1,
        beam_speed: 4.0,
    }
}

/// The collision fraction at which a method is run: the longest that it
/// takes, and one for a method that takes any.
fn collision_fraction(method: Method) -> f64 {
    method.longest_step().unwrap_or(1.0).min(1.0)
}

/// What one run saw of one method, one way of drawing the angle and one
/// time `ε`.
struct Looked {
    one_step: f64,
    at_the_time: f64,
    tally: Tally,
}

/// A time written without the noughts at its end.
fn written(time: f64) -> String {
    format!("{:.5}", time)
        .trim_end_matches('0')
        .trim_end_matches('.')
        .to_string()
}

pub fn run(request: &Request) -> Result<TestResult, String> {
    let settings = request.settings(settings())?;
    if settings.time != TIME {
        return Err(format!(
            "the time of Test 19 is {TIME}: what the plasma leaves is known at that time alone"
        ));
    }
    for &method in &settings.methods {
        if !matches!(method, Method::Nanbu | Method::Bird | Method::HDsmc(_)) {
            return Err(format!(
                "Test 19 takes Bird's scheme, Nanbu's and H-DSMC, and not {method}"
            ));
        }
    }
    // The steps of a method in the time of the test: a whole number.
    let steps_of = |method: Method, pairing: f64| -> Result<usize, String> {
        let step = pairing * collision_fraction(method);
        let steps = (TIME / step).round() as usize;
        if steps == 0 || (steps as f64 * step - TIME).abs() > 1e-9 * TIME {
            return Err(format!(
                "the time, {TIME}, is not a whole number of steps of {method} with pairs kept \
                 for {pairing}: its step is {step}"
            ));
        }
        Ok(steps)
    };
    let mut cases = Vec::new();
    for &method in &settings.methods {
        for &pairing in &settings.collision_fractions {
            let steps = steps_of(method, pairing)?;
            for (which, &turn) in TURNS.iter().enumerate() {
                cases.push((method, pairing, which, turn, steps));
            }
        }
    }

    // The runs, several at once where the machine has the processors: a
    // run is known by its seed alone, so the result is the same.
    let [along, across] = TEMPERATURES;
    let one_run = |&seed: &u64| -> Result<Vec<Looked>, String> {
        let mut start = gas_at_rest(
            settings.particles,
            [along, across, across],
            &mut stream(seed, &[2]),
        );
        bring_to_rest_at_unit_temperature(&mut start);
        let at_the_start = anisotropy(&start);
        cases
            .iter()
            .map(|&(method, pairing, which, turn, steps)| {
                // The cell has a number density of one, so that a rate of
                // 1/ε is one collision of a particle in the time ε.
                let gas = ChargedParticles::new(1.0 / pairing, STRENGTH * pairing, turn);
                let zeta = collision_fraction(method);
                let step = pairing * zeta;
                let mut rng = stream_of(seed, method, pairing, which as u64);
                let mut velocities = start.clone();
                let mut scheme = Scheme::new(method, zeta);
                let mut tally = Tally::new();
                let mut one_step = 0.0;
                for at in 0..steps {
                    let report = scheme
                        .collide(&mut velocities, step, &gas, &mut rng)
                        .map_err(|refused| refused.to_string())?;
                    tally.add(&report);
                    if at == 0 {
                        one_step = anisotropy(&velocities) / at_the_start;
                    }
                }
                Ok(Looked {
                    one_step,
                    at_the_time: anisotropy(&velocities) / at_the_start,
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

    let formulas = HotterAlongOneAxis::new(along, across);
    let rate_of_the_plasma = formulas.rate_of_the_plasma(STRENGTH);

    // The curves: for each way of drawing the angle and each method, what
    // is left at the time against the time ε; and for Nanbu's scheme,
    // whose one step has a formula, what the first step leaves.
    let mut curves = Vec::new();
    let mut far = Vec::new();
    for look in [AT_THE_TIME, ONE_STEP] {
        for (which, &turn) in TURNS.iter().enumerate() {
            for &method in &settings.methods {
                if look == ONE_STEP && method != Method::Nanbu {
                    continue;
                }
                let mut tally = Tally::new();
                let mut points = Vec::new();
                for (case, &(of_case, pairing, of_turn, _, _)) in cases.iter().enumerate() {
                    if of_case != method || of_turn != which {
                        continue;
                    }
                    looked[case]
                        .iter()
                        .for_each(|looked| tally.add_tally(&looked.tally));
                    let samples: Vec<f64> = looked[case]
                        .iter()
                        .map(|looked| match look {
                            ONE_STEP => looked.one_step,
                            _ => looked.at_the_time,
                        })
                        .collect();
                    let (exact, predicted) = match look {
                        ONE_STEP => {
                            let left = formulas.left_by_one_pairing(turn, STRENGTH, pairing);
                            (left, Some(left))
                        }
                        _ => (LEFT_BY_THE_PLASMA, None),
                    };
                    let off: Vec<f64> = samples.iter().map(|left| left - exact).collect();
                    let off = Measured::of(&off);
                    if look == ONE_STEP && off.mean.abs() > 4.0 * off.error + 1e-12 {
                        far.push(format!("{} at {}", turn.label(), written(pairing)));
                    }
                    points.push(Point {
                        x: pairing,
                        quantity: None,
                        measured: Measured::of(&samples),
                        exact,
                        predicted,
                        off,
                        pairs_for_each_particle: None,
                    });
                }
                curves.push(Curve {
                    quantity: format!("{look}, {}", turn.label()),
                    method,
                    label: method.label(),
                    collision_fraction: Some(collision_fraction(method)),
                    longest_step: method.longest_step(),
                    points,
                    counted: Counted::from(&tally),
                });
            }
        }
    }

    // The lines: the gas of the time ε against the plasma, in the rate at
    // the start, with no particles.
    let longest = settings
        .collision_fractions
        .iter()
        .fold(0.0_f64, |longest, &pairing| longest.max(pairing));
    let x: Vec<f64> = (0..=HALVINGS)
        .map(|halving| longest / (1u64 << halving) as f64)
        .collect();
    let mut parameters = BTreeMap::from([
        ("time".to_string(), TIME),
        ("strength of the deflection".to_string(), STRENGTH),
        ("temperature along the hot axis".to_string(), along),
        ("temperature across it".to_string(), across),
        (
            "rate of the plasma at the start".to_string(),
            rate_of_the_plasma,
        ),
        ("left by the plasma".to_string(), LEFT_BY_THE_PLASMA),
        ("left by the plasma, its error".to_string(), ITS_ERROR),
    ]);
    let mut lines = Vec::new();
    for turn in TURNS {
        let y: Vec<f64> = x
            .iter()
            .map(|&pairing| {
                1.0 - formulas.rate_of_the_gas(turn, STRENGTH, pairing) / rate_of_the_plasma
            })
            .collect();
        let n = y.len();
        parameters.insert(
            format!("slope of the gas of the time, {}", turn.label()),
            ln(y[n - 2] / y[n - 1]) / ln(x[n - 2] / x[n - 1]),
        );
        lines.push(Line {
            name: UNDER_THE_PLASMA.to_string(),
            quantity: Some(turn.label().to_string()),
            method: None,
            collision_fraction: None,
            x: x.clone(),
            y,
        });
    }

    let of_one_step = if !settings.methods.contains(&Method::Nanbu) {
        "Nanbu's scheme was not asked for, so no first step is held to its formula.".to_string()
    } else if far.is_empty() {
        "What the first step of Nanbu's scheme leaves is within four of its errors of the \
         formula, for every way of drawing the angle and every time."
            .to_string()
    } else {
        format!(
            "What the first step of Nanbu's scheme leaves is NOT within four of its errors of \
             the formula for: {}.",
            far.join("; ")
        )
    };

    let mut result = TestResult {
        test: 19,
        title: TITLE.to_string(),
        gas: GAS.to_string(),
        version: env!("CARGO_PKG_VERSION").to_string(),
        x: "the time for which a pair is kept".to_string(),
        particles: settings.particles,
        seeds: settings.seeds(),
        parameters,
        curves,
        lines,
        cells_large_enough: true,
        notes: vec![
            "Charged particles deflect one another a little all the time. A scheme of pairs \
             keeps a pair together for a time ε and turns it once: that is a gas of its own, \
             the gas of the time ε, whose pairs all collide at the rate 1/ε. Every method is \
             run on that gas at the longest step that it takes, so that at one ε every method \
             makes one collision for each particle in a time ε. Nanbu's scheme, at a \
             collision fraction of one, is the scheme of Takizuka and Abe and of Nanbu."
                .to_string(),
            format!(
                "The curves are what is left of the difference of the temperatures at the time \
                 {TIME}, for each method and each way of drawing the angle. The field named \
                 exact is what the plasma leaves, {LEFT_BY_THE_PLASMA} ± {ITS_ERROR}: a number \
                 made ahead of time by runs, since no formula gives it. The field named off is \
                 what was left, less that."
            ),
            "The lines have no particles: how far the gas of the time ε is under the plasma in \
             the rate at which the difference falls at the start, as a share of that rate. \
             No collision step on that gas, of any order, takes this away."
                .to_string(),
            of_one_step,
        ],
    };
    result.judge_the_cells();
    Ok(result)
}
