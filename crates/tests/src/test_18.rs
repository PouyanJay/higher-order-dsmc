//! Test 18: a bound on the error of the time step.
//!
//! The third of the tests beyond the article (the build plan, Section
//! 10, step 10). The note `error-bound.md` proves how far a step of
//! H-DSMC of the order `m` can be off: by `B_m ζ^{m+1}` in one step and
//! by a constant times `ζ^m` at a fixed time, for the whole distribution
//! of any gas whose collision rate has a bound; and, of a quantity of
//! Maxwell molecules that relaxes at the rate `λ`, by `(λζ)^{m+1} /
//! (m+1)!` in one step and `λT (λζ)^m / (m+1)!` at the time `T`. This
//! test checks it, for the orders 1 to 5.
//!
//! It has two parts.
//!
//! **The scheme**, without particles: the lines of the result. Each is
//! computed from the probabilities that the collision step itself reads
//! ([`hdsmc::probabilities::Series`]), at steps from the longest of the
//! order down to a sixteenth of it:
//!
//! - the most that one step is off in total variation
//!   ([`off_at_the_most_in_one_step`]), under its bound
//!   ([`bound_of_one_step`]);
//! - the error of a quantity that relaxes at the rate 1, 1/2 or 1/3, as
//!   the sum over the groups of what each holds ([`left_by_the_groups`]);
//! - the error of the eighth moment of the speed, which is not linear:
//!   the step is run on the equations of Krook and Wu for the moments
//!   ([`Moments`]), against the exact solution of Bobylev and of Krook
//!   and Wu.
//!
//! Each in one step and at the time of the test. These numbers have no
//! scatter, and their slopes against the step are `m + 1` and `m`.
//!
//! **The particles**: the curves of the result. A gas of Maxwell
//! molecules at rest, hotter along one axis than across it, is taken
//! through the steps to the time of the test, and looked at after its
//! first step and at the end, against the exact answer and against what
//! the scheme gives. Two things are looked at: the share of the particles
//! that have not yet collided, which falls at the collision rate, and
//! the stress, which falls at half of it.
//!
//! After one step the particles that have not collided are those that
//! the step left in its first group, so their share has no scatter but
//! that of a whole number of particles. It does not say that the
//! collisions are right: it says that the step makes the numbers that
//! its probabilities ask for, which the proof for the particles takes
//! for granted (`error-bound.md`, Proposition 5). From the second step
//! on the same share scatters as any count does.
//!
//! # What the particles can show
//!
//! The error of a high order is small, and the particles scatter. Of
//! the stress, one step of the fifth order at its longest step is off by
//! `3 × 10⁻⁸`. So the result says, for every order, at which steps the
//! error of the particles stands clear of their scatter, by four of its
//! own errors in a hundred runs or more. Where two steps or more do, it
//! fits the slope of the error against the step, and gives beside it
//! the slope that the scheme has over the same steps: at the longest
//! steps of an order that is a little under `m + 1`. Where they do not,
//! the scheme alone gives the error.
//!
//! Every step is to divide the time of the test. With the time 2 the
//! longest step of the order `m` does: it is `2 / (m + 1)`.

use std::collections::BTreeMap;

use hdsmc::Tally;
use hdsmc::gas::MaxwellMolecules;
use hdsmc::math::{exp, ln};
use hdsmc::vector::Vector;

use crate::exact::{
    Bkw, Moments, bound_of_one_step, left_by_the_groups, off_at_the_most_in_one_step, power,
};
use crate::gas::{
    anisotropy, bring_to_rest_at_unit_temperature, gas_at_rest, share_not_yet_collided,
};
use crate::method::{Method, Scheme};
use crate::request::{Request, Settings, stream, stream_of};
use crate::result::{Counted, Curve, Line, Measured, Point, TestResult};

/// The name of the test.
pub const TITLE: &str = "A bound on the error of the time step";

/// The gas of the test.
pub const GAS: &str = "Maxwell molecules";

/// The time at which the gas is looked at, in mean collision times: the
/// longest step of every order divides it.
pub const TIME: f64 = 2.0;

/// The quantities of the particles, with the rate at which each relaxes,
/// in units of the collision rate.
pub const QUANTITIES: [(&str, f64); 2] = [
    ("the particles that have not yet collided", 1.0),
    ("the stress", 0.5),
];

/// The place among them of the particles that have not collided; the
/// other is the stress.
const NOT_COLLIDED: usize = 0;

/// The quantities of the scheme that relax at one rate.
const RATES: [(&str, f64); 3] = [
    ("the particles that have not yet collided", 1.0),
    ("the stress", 0.5),
    ("the heat flux", 1.0 / 3.0),
];

/// The moment of the scheme that does not: `z_4`, the eighth moment.
const EIGHTH: usize = 4;
const EIGHTH_MOMENT: &str = "the eighth moment of the speed";

/// The whole distribution, in total variation.
const DISTRIBUTION: &str = "the distribution";

pub(crate) const ONE_STEP: &str = "what one step leaves of";
pub(crate) const AT_THE_TIME: &str = "what is left at the time of";

pub(crate) const ERROR_OF_ONE_STEP: &str =
    "the error of one step, by the probabilities of the step";
pub(crate) const ERROR_AT_THE_TIME: &str =
    "the error at the time, by the probabilities of the step";
pub(crate) const BOUND_OF_ONE_STEP: &str = "the bound of the error of one step";
pub(crate) const BOUND_AT_THE_TIME: &str = "the bound of the error at the time";

/// How many times the longest step is halved for the lines of the
/// scheme.
const HALVINGS: usize = 4;

/// Below this an error of the scheme is in the last digits of the two
/// numbers of the size one that it is the difference of.
const LAST_DIGITS: f64 = 1e-12;

/// The errors of its own by which the error of a method is to be off
/// zero, to be said to stand clear of the scatter.
const CLEAR_OF_THE_SCATTER: f64 = 4.0;

/// The runs from which that is said at all: the scatter of a few runs is
/// itself not known well enough.
const RUNS_THAT_KNOW_THEIR_SCATTER: usize = 100;

/// The steps: the time over 2, 3, 4, 5, 6, 8, 10, 12, 16, 20 and 24.
/// The first five are the longest steps of the orders 1 to 5.
pub fn steps() -> Vec<f64> {
    [2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 24]
        .iter()
        .map(|&steps| TIME / steps as f64)
        .collect()
}

/// The methods: H-DSMC of the orders 1 to 5.
pub fn methods() -> Vec<Method> {
    (1..=5).map(Method::HDsmc).collect()
}

/// What the test runs with, unless the request says otherwise.
pub fn settings() -> Settings {
    Settings {
        particles: 25_000,
        runs: 128,
        seed: 1,
        collision_fractions: steps(),
        methods: methods(),
        time: TIME,
        // There is no beam in this test.
        beam_share: 0.1,
        beam_speed: 4.0,
    }
}

/// What one run saw of one method at one step.
struct Looked {
    /// What the first step left of each quantity.
    one_step: [f64; 2],
    /// What was left of each at the time of the test.
    at_the_time: [f64; 2],
    tally: Tally,
}

/// The slope of `ln |y|` against `ln x` through points that each have an
/// error, the least squares with the weights of the errors, and the
/// error of the slope.
fn slope(points: &[(f64, f64, f64)]) -> (f64, f64) {
    let of: Vec<(f64, f64, f64)> = points
        .iter()
        .map(|&(x, y, error)| {
            // A point with no scatter is given a small one, so that it
            // has a weight.
            let relative = (error / y.abs()).max(1e-6);
            (ln(x), ln(y.abs()), 1.0 / (relative * relative))
        })
        .collect();
    let weights: f64 = of.iter().map(|p| p.2).sum();
    let mean_x = of.iter().map(|p| p.2 * p.0).sum::<f64>() / weights;
    let mean_y = of.iter().map(|p| p.2 * p.1).sum::<f64>() / weights;
    let spread: f64 = of
        .iter()
        .map(|p| p.2 * (p.0 - mean_x) * (p.0 - mean_x))
        .sum();
    let slope = of
        .iter()
        .map(|p| p.2 * (p.0 - mean_x) * (p.1 - mean_y))
        .sum::<f64>()
        / spread;
    (slope, 1.0 / spread.sqrt())
}

/// The slope between the last two points of a line.
fn last_slope(x: &[f64], y: &[f64]) -> f64 {
    let n = x.len();
    ln(y[n - 2] / y[n - 1]) / ln(x[n - 2] / x[n - 1])
}

/// A step written as the article writes it.
fn written(zeta: f64) -> String {
    format!("{:.4}", zeta)
        .trim_end_matches('0')
        .trim_end_matches('.')
        .to_string()
}

pub fn run(request: &Request) -> Result<TestResult, String> {
    let settings = request.settings(settings())?;
    let gas = MaxwellMolecules::new(1.0);
    let time = settings.time;
    let cases = settings.cases();
    let steps_of = |zeta: f64| (time / zeta).round() as usize;
    for &zeta in &settings.collision_fractions {
        let steps = steps_of(zeta);
        if steps == 0 || (steps as f64 * zeta - time).abs() > 1e-9 * time {
            return Err(format!(
                "the time, {time}, is not a whole number of steps of {zeta}"
            ));
        }
    }

    // The runs, several at once where the machine has the processors: a
    // run is known by its seed alone, so the result is the same.
    let one_run = |&seed: &u64| -> Result<Vec<Looked>, String> {
        let mut start = gas_at_rest(settings.particles, [2.2, 0.4, 0.4], &mut stream(seed, &[2]));
        bring_to_rest_at_unit_temperature(&mut start);
        let stress_at_the_start = anisotropy(&start);
        let left = |velocities: &[Vector]| {
            let mut left = [0.0; 2];
            left[NOT_COLLIDED] = share_not_yet_collided(velocities, &start, start.len());
            left[1 - NOT_COLLIDED] = anisotropy(velocities) / stress_at_the_start;
            left
        };

        cases
            .iter()
            .map(|&(method, zeta)| {
                let mut rng = stream_of(seed, method, zeta, 0);
                let mut velocities = start.clone();
                let mut scheme = Scheme::new(method, zeta);
                let mut tally = Tally::new();
                let mut one_step = [0.0; 2];
                for step in 0..steps_of(zeta) {
                    let report = scheme
                        .collide(&mut velocities, zeta, &gas, &mut rng)
                        .map_err(|refused| refused.to_string())?;
                    tally.add(&report);
                    if step == 0 {
                        one_step = left(&velocities);
                    }
                }
                Ok(Looked {
                    one_step,
                    at_the_time: left(&velocities),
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

    // The curves: for each look, each quantity and each method, what
    // was left against the step.
    let looks = [ONE_STEP, AT_THE_TIME];
    let mut curves = Vec::new();
    for (look, &name_of_the_look) in looks.iter().enumerate() {
        for (which, &(quantity, rate)) in QUANTITIES.iter().enumerate() {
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
                        .map(|looked| match look {
                            0 => looked.one_step[which],
                            _ => looked.at_the_time[which],
                        })
                        .collect();
                    let (exact, predicted) = match look {
                        0 => (exp(-rate * zeta), method.leaves(rate * zeta)),
                        _ => (
                            exp(-rate * time),
                            power(method.leaves(rate * zeta), steps_of(zeta)),
                        ),
                    };
                    let off: Vec<f64> = samples.iter().map(|left| left - exact).collect();
                    points.push(Point {
                        x: zeta,
                        quantity: None,
                        measured: Measured::of(&samples),
                        exact,
                        predicted: Some(predicted),
                        off: Measured::of(&off),
                        pairs_for_each_particle: None,
                    });
                }
                curves.push(Curve {
                    quantity: format!("{name_of_the_look} {quantity}"),
                    method,
                    label: method.label(),
                    collision_fraction: None,
                    longest_step: method.longest_step(),
                    points,
                    counted: Counted::from(&tally),
                });
            }
        }
    }

    // The lines: the scheme without particles, for every order asked
    // for, at steps that divide the time, from the longest that the
    // order takes down to a sixteenth of it.
    let bkw = Bkw::from_the_farthest();
    let mut lines = Vec::new();
    let mut parameters = BTreeMap::from([
        ("time".to_string(), time),
        ("k_at_the_start".to_string(), bkw.k_at_the_start),
    ]);
    for (name, rate) in RATES {
        parameters.insert(format!("rate of {name}"), rate);
    }
    let mut under_the_bound = true;
    for &method in &settings.methods {
        let Method::HDsmc(order) = method else {
            continue;
        };
        let longest = method.longest_step().unwrap_or(1.0);
        let fewest = (time / longest - 1e-9).ceil().max(1.0) as usize;
        let numbers: Vec<usize> = (0..=HALVINGS).map(|halving| fewest << halving).collect();
        let x: Vec<f64> = numbers.iter().map(|&steps| time / steps as f64).collect();
        let bound = bound_of_one_step(order);
        parameters.insert(format!("bound of one step, order {order}"), bound);
        // A line is cut where it comes down to the last digits of the
        // numbers that it is the difference of.
        let mut line = |name: &str, quantity: &str, y: Vec<f64>| {
            let kept = y
                .iter()
                .position(|&y| y < LAST_DIGITS)
                .unwrap_or(y.len())
                .max(2);
            lines.push(Line {
                name: name.to_string(),
                quantity: Some(quantity.to_string()),
                method: Some(method),
                collision_fraction: None,
                x: x[..kept].to_vec(),
                y: y[..kept].to_vec(),
            });
        };

        // The whole distribution: what a step is off at the most, and
        // the bounds of the note.
        let off: Vec<f64> = x
            .iter()
            .map(|&zeta| off_at_the_most_in_one_step(order, zeta))
            .collect();
        let bounds: Vec<f64> = x
            .iter()
            .map(|&zeta| bound * power(zeta, order + 1))
            .collect();
        under_the_bound &= off.iter().zip(&bounds).all(|(off, bound)| off <= bound);
        parameters.insert(
            format!("slope of one step of the scheme, order {order}"),
            last_slope(&x, &off),
        );
        line(ERROR_OF_ONE_STEP, DISTRIBUTION, off);
        line(BOUND_OF_ONE_STEP, DISTRIBUTION, bounds);
        line(
            BOUND_AT_THE_TIME,
            DISTRIBUTION,
            x.iter()
                .map(|&zeta| bound * hdsmc::math::exp_m1(time) * power(zeta, order))
                .collect(),
        );

        // The quantities that relax at one rate.
        for (name, rate) in RATES {
            let left: Vec<f64> = x
                .iter()
                .map(|&zeta| left_by_the_groups(order, zeta, rate))
                .collect();
            let one_step: Vec<f64> = x
                .iter()
                .zip(&left)
                .map(|(&zeta, left)| (left - exp(-rate * zeta)).abs())
                .collect();
            let at_the_time: Vec<f64> = numbers
                .iter()
                .zip(&left)
                .map(|(&steps, &left)| (power(left, steps) - exp(-rate * time)).abs())
                .collect();
            let factorial: f64 = (1..=order + 1).map(|k| k as f64).product();
            under_the_bound &= x.iter().zip(&one_step).zip(&at_the_time).all(
                |((&zeta, &one_step), &at_the_time)| {
                    let step = power(rate * zeta, order + 1) / factorial;
                    one_step <= step * (1.0 + 1e-9) + 1e-15
                        && at_the_time <= time / zeta * step * (1.0 + 1e-9) + 1e-15
                },
            );
            if name == "the stress" {
                // Over the longest three steps, where the error of the
                // high orders is still above the last digits.
                parameters.insert(
                    format!("slope at the time of the scheme, order {order}"),
                    last_slope(&x[..3], &at_the_time[..3]),
                );
            }
            line(ERROR_OF_ONE_STEP, name, one_step);
            line(ERROR_AT_THE_TIME, name, at_the_time);
        }

        // The eighth moment of the gas of Test 3, which is not linear.
        let start = Moments::of_bkw(bkw.k_at_the_start, EIGHTH);
        let exact = |at: f64| Moments::of_bkw(bkw.k(at), EIGHTH)[EIGHTH];
        let mut one_step = Vec::new();
        let mut at_the_time = Vec::new();
        for (&steps, &zeta) in numbers.iter().zip(&x) {
            let mut moments = start.clone();
            for step in 0..steps {
                moments = Moments::after_a_step(&moments, order, zeta);
                if step == 0 {
                    one_step.push((moments[EIGHTH] - exact(zeta)).abs());
                }
            }
            at_the_time.push((moments[EIGHTH] - exact(time)).abs());
        }
        line(ERROR_OF_ONE_STEP, EIGHTH_MOMENT, one_step);
        line(ERROR_AT_THE_TIME, EIGHTH_MOMENT, at_the_time);
    }

    // Where the error of the particles stands clear of their scatter,
    // and the slope of it where two steps or more do.
    let mut seen = Vec::new();
    let mut not_seen = Vec::new();
    for curve in &curves {
        if curve.method.order().is_none() {
            continue;
        }
        let clear: Vec<&Point> = curve
            .points
            .iter()
            .filter(|point| {
                // A step that asks for a whole number of collisions
                // gives every run the same number that have not
                // collided: no scatter at all, and clear if it is off.
                point.off.runs >= RUNS_THAT_KNOW_THEIR_SCATTER
                    && point.off.mean != 0.0
                    && point.off.mean.abs() >= CLEAR_OF_THE_SCATTER * point.off.error
            })
            .collect();
        let of = format!("{}, {}", curve.label, curve.quantity);
        if clear.is_empty() {
            not_seen.push(of);
            continue;
        }
        let at: Vec<String> = clear.iter().map(|point| written(point.x)).collect();
        let mut said = format!("{of}: at the steps {}", at.join(", "));
        if clear.len() >= 2 {
            let measured: Vec<(f64, f64, f64)> = clear
                .iter()
                .map(|point| (point.x, point.off.mean, point.off.error))
                .collect();
            let of_the_scheme: Vec<(f64, f64, f64)> = clear
                .iter()
                .map(|point| {
                    let off = point.predicted.unwrap_or(point.exact) - point.exact;
                    (point.x, off, point.off.error)
                })
                .collect();
            let (fitted, error) = slope(&measured);
            let (scheme, _) = slope(&of_the_scheme);
            parameters.insert(format!("slope measured, {of}"), fitted);
            parameters.insert(format!("slope measured, {of}, its error"), error);
            parameters.insert(format!("slope of the scheme there, {of}"), scheme);
            // The error of a fit through points that have no scatter
            // is nothing, and is not written as one.
            let its_error = if error >= 0.005 {
                format!(" ± {error:.2}")
            } else {
                String::new()
            };
            said.push_str(&format!(
                ", with the slope {fitted:.2}{its_error}, where the scheme has {scheme:.2} \
                 over the same steps"
            ));
        }
        seen.push(said);
    }
    let of_the_particles = if seen.is_empty() {
        "In these runs the error of no method stands clear of the scatter of the particles."
            .to_string()
    } else {
        format!(
            "The error of the particles stands clear of their scatter, by \
             {CLEAR_OF_THE_SCATTER} of its own errors in {RUNS_THAT_KNOW_THEIR_SCATTER} runs \
             or more, for: {}.",
            seen.join("; ")
        )
    };
    let of_the_rest = if not_seen.is_empty() {
        "It does so at one step or more of every method and quantity.".to_string()
    } else {
        format!(
            "It does not at any step for: {}. There the scheme alone gives the error.",
            not_seen.join("; ")
        )
    };

    let mut result = TestResult {
        test: 18,
        title: TITLE.to_string(),
        gas: GAS.to_string(),
        version: env!("CARGO_PKG_VERSION").to_string(),
        x: "the collision fraction of the step".to_string(),
        particles: settings.particles,
        seeds: settings.seeds(),
        parameters,
        curves,
        lines,
        cells_large_enough: true,
        notes: vec![
            "The bound is proved in error-bound.md: one step of H-DSMC of the order m is off by \
             B ζ^(m+1) at the most in total variation, and a fixed time T by B (e^T - 1) ζ^m, \
             for any gas whose collision rate has a bound; a quantity of Maxwell molecules that \
             relaxes at the rate λ is off by (λζ)^(m+1) / (m+1)! in one step and by \
             λT (λζ)^m / (m+1)! at the time T, as a share of what it was at the start."
                .to_string(),
            format!(
                "The lines are the scheme without particles, from the probabilities that the \
                 collision step reads: what one step is off at the most in total variation, \
                 the error of a quantity that relaxes at the rate 1, 1/2 or 1/3, and the error \
                 of the eighth moment of the speed by the equations of Krook and Wu, each in \
                 one step and at the time {time}. {}",
                if under_the_bound {
                    "Every one of them is under its bound."
                } else {
                    "NOT every one of them is under its bound."
                }
            ),
            "The curves are the particles of a gas hotter along one axis: the share of them \
             that has not yet collided, and the stress, after one step and at the time. The \
             error of a step is what was left, less what the collision equation leaves: the \
             field named off. What the scheme gives is the field named predicted. After one \
             step the particles that have not collided are those that the step left in its \
             first group: their share has no scatter but that of a whole number, and says \
             that the step makes the numbers that its probabilities ask for."
                .to_string(),
            of_the_particles,
            of_the_rest,
        ],
    };
    result.judge_the_cells();
    Ok(result)
}
