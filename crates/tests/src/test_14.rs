//! Test 14: longer and longer steps.
//!
//! The relaxation of Fig. 8 of the article, a gas of Maxwell molecules
//! hotter along one axis than across it, taken through one step, at steps
//! from a tenth of a mean collision time to several. Each method runs as
//! far as it can: Nanbu's scheme stops at `ζ = 1` and the method of order
//! `m` at `2/(m+1)`; Bird's scheme and the exact weights of Eq. (24) take
//! any step. Measured: the error of the step in the anisotropy, and the
//! pairs that the step selects. Against: the exact relaxation, `e^{-ζ/2}`.

use std::collections::BTreeMap;

use hdsmc::Tally;
use hdsmc::gas::MaxwellMolecules;
use hdsmc::math::exp;

use crate::exact::anisotropy_of_group;
use crate::gas::{anisotropy, bring_to_rest_at_unit_temperature, gas_at_rest};
use crate::method::{Method, Scheme};
use crate::request::{Request, Settings, stream, stream_of};
use crate::result::{Counted, Curve, Line, Measured, Point, TestResult, evenly};

pub(crate) const QUANTITY: &str = "the share of the anisotropy that one step leaves";

/// The name of the test in the article.
pub const TITLE: &str = "Longer and longer steps";

/// The gas of the test.
pub const GAS: &str = "Maxwell molecules";

/// What the test runs with, unless the request says otherwise.
pub fn settings() -> Settings {
    Settings {
        particles: 50_000,
        runs: 8,
        seed: 1,
        collision_fractions: vec![0.1, 0.2, 0.3, 0.4, 0.5, 2.0 / 3.0, 0.8, 1.0, 1.5, 2.0, 3.0],
        methods: vec![
            Method::Nanbu,
            Method::HDsmc(2),
            Method::HDsmc(3),
            Method::Bird,
            Method::ExactWeights,
        ],
        // One step: there is no time to give, and there is no beam.
        time: 1.0,
        beam_share: 0.1,
        beam_speed: 4.0,
    }
}

pub fn run(request: &Request) -> Result<TestResult, String> {
    let settings = request.settings(settings())?;
    let gas = MaxwellMolecules::new(1.0);
    let cases = settings.cases();

    let mut left: Vec<Vec<f64>> = vec![Vec::with_capacity(settings.runs); cases.len()];
    let mut pairs = vec![0.0; cases.len()];
    let mut tallies = vec![Tally::new(); cases.len()];

    for seed in settings.seeds() {
        let mut start = gas_at_rest(settings.particles, [2.2, 0.4, 0.4], &mut stream(seed, &[0]));
        bring_to_rest_at_unit_temperature(&mut start);
        let before = anisotropy(&start);
        for (case, &(method, zeta)) in cases.iter().enumerate() {
            let mut rng = stream_of(seed, method, zeta, 0);
            let mut velocities = start.clone();
            let report = Scheme::new(method, zeta)
                .collide(&mut velocities, zeta, &gas, &mut rng)
                .map_err(|refused| refused.to_string())?;
            tallies[case].add(&report);
            pairs[case] += report.collisions as f64 / settings.particles as f64;
            left[case].push(anisotropy(&velocities) / before);
        }
    }

    // What one step of a method is to leave: by its order, or, for the
    // exact weights, by the shares of the groups that it has.
    let predicted = |method: Method, zeta: f64| match method {
        Method::ExactWeights => Scheme::new(method, zeta)
            .shares(zeta)
            .expect("the exact weights have groups")
            .iter()
            .enumerate()
            .map(|(j, share)| share * anisotropy_of_group(j))
            .sum(),
        _ => method.leaves_at(zeta / 2.0, zeta),
    };

    let mut curves: Vec<Curve> = Vec::new();
    for &method in &settings.methods {
        let mut tally = Tally::new();
        let mut points = Vec::new();
        for (case, &(of, zeta)) in cases.iter().enumerate() {
            if of != method {
                continue;
            }
            tally.add_tally(&tallies[case]);
            let exact = exp(-zeta / 2.0);
            let off: Vec<f64> = left[case].iter().map(|left| left - exact).collect();
            points.push(Point {
                x: zeta,
                quantity: None,
                measured: Measured::of(&left[case]),
                exact,
                predicted: Some(predicted(method, zeta)),
                off: Measured::of(&off),
                pairs_for_each_particle: Some(pairs[case] / settings.runs as f64),
            });
        }
        if points.is_empty() {
            continue;
        }
        curves.push(Curve {
            quantity: QUANTITY.to_string(),
            method,
            label: method.label(),
            collision_fraction: None,
            longest_step: method.longest_step(),
            points,
            counted: Counted::from(&tally),
        });
    }

    // The error of one step by the order of the method, as far as the
    // method goes.
    let longest_asked = settings
        .collision_fractions
        .iter()
        .copied()
        .fold(0.0, f64::max);
    let lines = settings
        .methods
        .iter()
        .filter(|method| method.order().is_some())
        .map(|&method| {
            let to = method
                .longest_step()
                .map_or(longest_asked, |longest| longest.min(longest_asked));
            let steps = evenly(0.0, to, 101);
            Line {
                name: "the error of one step, by the order of the method".to_string(),
                quantity: None,
                method: Some(method),
                collision_fraction: None,
                y: steps
                    .iter()
                    .map(|&zeta| method.leaves_at(zeta / 2.0, zeta) - exp(-zeta / 2.0))
                    .collect(),
                x: steps,
            }
        })
        .collect();

    let mut result = TestResult {
        test: 14,
        title: TITLE.to_string(),
        gas: GAS.to_string(),
        version: env!("CARGO_PKG_VERSION").to_string(),
        x: "the collision fraction of the step".to_string(),
        particles: settings.particles,
        seeds: settings.seeds(),
        parameters: BTreeMap::from([
            ("temperature_along_x".to_string(), 2.2),
            ("temperature_across".to_string(), 0.4),
        ]),
        curves,
        lines,
        cells_large_enough: true,
        notes: vec![
            "The error of a step is the share of the anisotropy that the step left, less the \
             exp(-ζ/2) that the collision equation leaves: the field named off."
                .to_string(),
            "Every method selects ζ/2 pairs for each particle in a step, whatever its error."
                .to_string(),
        ],
    };
    result.judge_the_cells();
    Ok(result)
}
