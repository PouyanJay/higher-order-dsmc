//! Test 7: diffusion, argon drifting through helium.
//!
//! One cell of equal parts of argon and helium, at rest as a whole, in
//! which the argon drifts one way and the helium the other. Measured: how
//! fast the drift between the two gases dies away. Against: for Maxwell
//! molecules, an exponential decay at the rate
//!
//! ```text
//! ν = κ₁₂ n (x₁ m₁ + x₂ m₂) / (m₁ + m₂),
//! ```
//!
//! with `κ₁₂` the collision rate of two unlike molecules, and `x` and `m`
//! the shares and the masses of the two gases
//! ([`crate::mixture::rate_of_the_drift`]). It gives the diffusion
//! coefficient of the pair, `D₁₂ = kT / (n m_r κ₁₂)`.
//!
//! The mean velocities of the two gases obey linear equations, so one
//! step of a method of order `m` leaves the series of `e^{-ν Δt}` to that
//! order of the drift, and Bird's scheme `e^{-ν Δt}` itself. In a flow
//! the drift is made anew in every step, as the stress is in a sheared
//! gas, and the diffusion coefficient that a method is to give a flow is
//! that of the gas times [`coefficient_by_the_step`] at `ν Δt`: a
//! prediction, which Test 13 is to confirm.
//!
//! # The step
//!
//! This is the first test of H-DSMC for a mixture (Section 3 of the build
//! plan, the method for a mixture). Each pair of gases has its own bound
//! of the collision rate, levelled so that a molecule of either gas meets
//! others at one rate `μ`, the larger of the two
//! ([`crate::mixture::rate_of_the_mixture`]), and the collision fraction
//! of a step is `ζ = μ Δt`. A step of the collision fraction `ζ` of this
//! test is `Δt = ζ / μ` for every method. The baselines take the largest
//! bound for every pair, so their own collision fraction is larger, by
//! `κ₁₂ / μ`.

use std::collections::BTreeMap;

use hdsmc::Tally;
use hdsmc::math::{exp, ln};

use crate::exact::power;
use crate::flow::{coefficient_by_the_step, slope};
use crate::method::Scheme;
use crate::mixture::{
    diffusion_coefficient, drifts, masses, maxwell_molecules, rate_of_the_drift,
    rate_of_the_mixture, rates, two_gases,
};
use crate::request::{
    Request, Settings, methods_of_every_comparison, steps_of_every_comparison, stream, stream_of,
};
use crate::result::{Counted, Curve, Line, Measured, Point, TestResult, evenly};

pub(crate) const DRIFT: &str = "the drift between the two gases, over that at the start";
pub(crate) const RATE: &str = "the rate at which the drift decays, over the exact rate";

/// The name of the test in the article.
pub const TITLE: &str = "Diffusion: argon drifting through helium";
/// The gas of the test.
pub const GAS: &str = "argon and helium";

/// The share of argon among the molecules: equal parts, as in Tests 12
/// and 13.
pub const ARGON: f64 = 0.5;

/// The drift of the argon at the start, in thermal speeds of a molecule
/// of the mean mass. The helium drifts the other way, so that the
/// mixture is at rest as a whole.
pub const DRIFT_OF_ARGON: f64 = 0.2;

/// The rate of the decay is read from the drift while this share of it
/// or more is left: below it the scatter of the particles takes over.
pub const LEFT_AT_THE_LEAST: f64 = 0.2;

/// What the test runs with, unless the request says otherwise.
pub fn settings() -> Settings {
    Settings {
        particles: 40_000,
        runs: 4,
        seed: 1,
        collision_fractions: steps_of_every_comparison(),
        methods: methods_of_every_comparison(),
        time: 5.0,
        // There is no beam in this test.
        beam_share: 0.1,
        beam_speed: 4.0,
    }
}

pub fn run(request: &Request) -> Result<TestResult, String> {
    let settings = request.settings(settings())?;
    let gas = maxwell_molecules();
    let masses = masses();
    let rate = rate_of_the_drift(ARGON);
    let of_the_mixture = rate_of_the_mixture(ARGON);
    let cases = settings.cases();
    let time_step_of = |zeta: f64| zeta / of_the_mixture;
    let steps_of = |zeta: f64| ((settings.time / time_step_of(zeta)).round() as usize).max(1);
    // At rest as a whole: the momenta of the two gases cancel.
    let at_the_start = [
        DRIFT_OF_ARGON,
        -DRIFT_OF_ARGON * ARGON * masses[0] / ((1.0 - ARGON) * masses[1]),
    ];
    let drift_at_the_start = at_the_start[0] - at_the_start[1];

    // For each case: the drift after each step, in each run, and the rate
    // of its decay in each run.
    let mut measured: Vec<Vec<Vec<f64>>> = cases
        .iter()
        .map(|&(_, zeta)| vec![Vec::with_capacity(settings.runs); steps_of(zeta) + 1])
        .collect();
    let mut rates_measured: Vec<Vec<f64>> = vec![Vec::with_capacity(settings.runs); cases.len()];
    let mut tallies = vec![Tally::new(); cases.len()];
    for seed in settings.seeds() {
        let (start, gases) = two_gases(
            settings.particles,
            ARGON,
            [1.0, 1.0],
            at_the_start,
            &mut stream(seed, &[0]),
        );
        for (case, &(method, zeta)) in cases.iter().enumerate() {
            let time_step = time_step_of(zeta);
            let mut rng = stream_of(seed, method, zeta, 0);
            let mut velocities = start.clone();
            let mut scheme = Scheme::new(method, zeta);
            let (mut times, mut logarithms) = (Vec::new(), Vec::new());
            for (point, lefts) in measured[case].iter_mut().enumerate() {
                if point > 0 {
                    let report = scheme
                        .collide_a_mixture(&mut velocities, &gases, time_step, &gas, &mut rng)
                        .map_err(|refused| refused.to_string())?;
                    tallies[case].add(&report);
                }
                let [of_argon, of_helium] = drifts(&velocities, &gases);
                let left = (of_argon - of_helium) / drift_at_the_start;
                lefts.push(left);
                let time = point as f64 * time_step;
                if exp(-rate * time) >= LEFT_AT_THE_LEAST && left > 0.0 {
                    times.push(time);
                    logarithms.push(ln(left));
                }
            }
            if times.len() >= 2 {
                rates_measured[case].push(-slope(&times, &logarithms) / rate);
            }
        }
    }

    let mut curves = Vec::new();
    for (case, &(method, zeta)) in cases.iter().enumerate() {
        let time_step = time_step_of(zeta);
        let leaves = method.leaves(rate * time_step);
        let points = measured[case]
            .iter()
            .enumerate()
            .map(|(steps, samples)| {
                let time = steps as f64 * time_step;
                let exact = exp(-rate * time);
                let off: Vec<f64> = samples.iter().map(|sample| sample - exact).collect();
                Point {
                    x: time,
                    quantity: None,
                    measured: Measured::of(samples),
                    exact,
                    predicted: Some(power(leaves, steps)),
                    off: Measured::of(&off),
                    pairs_for_each_particle: None,
                }
            })
            .collect();
        curves.push(Curve {
            quantity: DRIFT.to_string(),
            method,
            label: method.label(),
            collision_fraction: Some(zeta),
            longest_step: method.longest_step(),
            points,
            counted: Counted::from(&tallies[case]),
        });
    }
    // The rate of the decay: one curve for each method, along the step.
    for &method in &settings.methods {
        let points: Vec<Point> = cases
            .iter()
            .enumerate()
            .filter(|&(case, &(of, _))| of == method && rates_measured[case].len() >= 2)
            .map(|(case, &(_, zeta))| {
                let samples = &rates_measured[case];
                let x = rate * time_step_of(zeta);
                let off: Vec<f64> = samples.iter().map(|sample| sample - 1.0).collect();
                Point {
                    x: zeta,
                    quantity: None,
                    measured: Measured::of(samples),
                    exact: 1.0,
                    predicted: Some(-ln(method.leaves(x)) / x),
                    off: Measured::of(&off),
                    pairs_for_each_particle: None,
                }
            })
            .collect();
        if points.is_empty() {
            continue;
        }
        let mut tally = Tally::new();
        for (case, &(of, _)) in cases.iter().enumerate() {
            if of == method {
                tally.add_tally(&tallies[case]);
            }
        }
        curves.push(Curve {
            quantity: RATE.to_string(),
            method,
            label: method.label(),
            collision_fraction: None,
            longest_step: method.longest_step(),
            points,
            counted: Counted::from(&tally),
        });
    }

    let times = evenly(0.0, settings.time, 121);
    let mut lines = vec![Line {
        name: "the exact answer".to_string(),
        quantity: Some(DRIFT.to_string()),
        method: None,
        collision_fraction: None,
        y: times.iter().map(|&time| exp(-rate * time)).collect(),
        x: times,
    }];
    // What each method is to give a flow, along the step.
    let steps = evenly(0.0, 1.0, 101);
    for &method in &settings.methods {
        let reach = method.longest_step().unwrap_or(1.0);
        let along: Vec<f64> = steps
            .iter()
            .copied()
            .filter(|&zeta| zeta > 0.0 && zeta <= reach)
            .collect();
        lines.push(Line {
            name: "the diffusion coefficient that the method is to give a flow, over that of \
                   the gas"
                .to_string(),
            quantity: Some("diffusion coefficient".to_string()),
            method: Some(method),
            collision_fraction: None,
            y: along
                .iter()
                .map(|&zeta| coefficient_by_the_step(method, rate * time_step_of(zeta)))
                .collect(),
            x: along,
        });
    }

    let [alike_argon, unlike, alike_helium] = rates();
    let mut result = TestResult {
        test: 7,
        title: TITLE.to_string(),
        gas: GAS.to_string(),
        version: env!("CARGO_PKG_VERSION").to_string(),
        x: "time, in mean collision times of a molecule".to_string(),
        particles: settings.particles,
        seeds: settings.seeds(),
        parameters: BTreeMap::from([
            ("time".to_string(), settings.time),
            ("share_of_argon".to_string(), ARGON),
            ("mass_of_argon".to_string(), masses[0]),
            ("mass_of_helium".to_string(), masses[1]),
            ("rate_of_two_of_argon".to_string(), alike_argon),
            ("rate_of_one_of_each".to_string(), unlike),
            ("rate_of_two_of_helium".to_string(), alike_helium),
            ("rate_of_the_mixture".to_string(), of_the_mixture),
            ("rate_of_the_drift".to_string(), rate),
            ("diffusion_coefficient".to_string(), diffusion_coefficient()),
            ("drift_of_argon_at_the_start".to_string(), at_the_start[0]),
            ("drift_of_helium_at_the_start".to_string(), at_the_start[1]),
            ("read_while_left".to_string(), LEFT_AT_THE_LEAST),
        ]),
        curves,
        lines,
        cells_large_enough: true,
        notes: vec![
            format!(
                "Argon and helium are Maxwell molecules of the masses {:.4} and {:.4}, in the \
                 mean mass of the two. Two atoms of argon meet at the rate {alike_argon:.4}, one \
                 of each at {unlike:.4} and two of helium at {alike_helium:.4}, at unit number \
                 density: the ratio of the variable hard spheres of Bird's tables at 200 K, \
                 scaled so that a molecule in equal parts has one collision in a unit of time.",
                masses[0], masses[1],
            ),
            format!(
                "The drift decays at the rate {rate:.4}, and the diffusion coefficient of the \
                 pair is {:.4} at unit temperature and number density.",
                diffusion_coefficient(),
            ),
            format!(
                "A step of the collision fraction ζ is ζ / {of_the_mixture:.4} long for every \
                 method: {of_the_mixture:.4} is the rate at which an atom of argon meets others, \
                 the larger of the two, and the bounds of H-DSMC are levelled to it. Bird's \
                 scheme and Nanbu's draw their pairs with the largest bound of the three, so \
                 their own collision fraction is {:.4} ζ, and select each pair in proportion to \
                 the bound of its two gases. So the pairs that a method is counted to have \
                 selected are those of a bound for each pair of gases, for every method, and \
                 H-DSMC selects more than the two by what its levelling adds.",
                unlike / of_the_mixture,
            ),
            format!(
                "The rate of the decay is the slope of the logarithm of the drift, run by run, \
                 while the share {LEFT_AT_THE_LEAST} of the drift or more is left."
            ),
        ],
    };
    result.judge_the_cells();
    Ok(result)
}
