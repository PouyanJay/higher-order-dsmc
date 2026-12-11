//! Test 4: one map of the error.
//!
//! Five relaxations of a gas of Maxwell molecules at rest, each taken
//! through one step: the beam of Test 1; a gas hotter along one axis than
//! across it, which carries a stress; a gas whose hot particles drift one
//! way and its cold ones the other, which carries a heat flux; and the gas
//! of Test 3, in its fourth moment and in its fast particles. Measured:
//! the share of each quantity that one step leaves, and with it the error
//! of the step. Against: Eq. (34), `(νζ)^{m+1} / (m+1)!` for a quantity
//! that relaxes at the rate `ν`.
//!
//! The first four are linear in the distribution and relax at one rate
//! each: 1, 1/2, 1/3 and 1/3 of the collision rate. For them Eq. (34)
//! holds, and one step of the order `m` leaves `Σ_{k ≤ m} (-νζ)^k / k!`.
//!
//! The fast particles are another matter, and are not on the map: the
//! article keeps them beside it. Their share is linear in the
//! distribution, but it does not relax at one rate: it starts at about a
//! seventh of the collision rate and ends at a third, and Eq. (34) is not
//! its error. A step of the order `m` gives the series of the exact
//! solution in the step up to `ζ^m`, and that is what it is measured
//! against. Its error is that of Eq. (34) at a rate of about 0.19 for the
//! first order, 0.32 for the second and 0.25 for the third. Its point is
//! given at a sixth, the rate of the parameter `K` of the solution, which
//! is a place to list it at and nothing more.
//!
//! The step adds only a few fast particles to a cell, so this is the one
//! quantity of the test that a browser cannot measure: its error is below
//! the scatter of some thousands of runs, and the article takes it from
//! runs made ahead of time.

use std::collections::BTreeMap;

use hdsmc::Tally;
use hdsmc::gas::MaxwellMolecules;
use hdsmc::math::exp;
use hdsmc::vector::Vector;

use crate::exact::{Bkw, share_of_a_maxwellian_beyond};
use crate::gas::{
    anisotropy, bkw_gas, bring_to_rest_at_unit_temperature, fourth_moment,
    fourth_moment_in_equilibrium, gas_at_rest, gas_with_a_heat_flux, heat_flux, share_beyond,
    share_not_yet_collided,
};
use crate::method::{Method, Scheme};
use crate::request::{
    Request, Settings, methods_of_every_comparison, steps_of_every_comparison, stream, stream_of,
};
use crate::result::{Counted, Curve, Line, Measured, Point, TestResult, evenly};
use crate::test_1::{SPREAD_OF_THE_BEAM, a_beam_in_a_gas, particles_of_the_beam};
use crate::test_3::FAST;

pub(crate) const LEFT: &str = "the share of the quantity that one step leaves";

/// The quantities of the map, with the rate at which each relaxes, in
/// units of the collision rate.
pub const QUANTITIES: [(&str, f64); 5] = [
    ("the beam", 1.0),
    ("the stress", 0.5),
    ("the heat flux", 1.0 / 3.0),
    ("the fourth moment", 1.0 / 3.0),
    ("the fast particles", 1.0 / 6.0),
];

const BEAM: usize = 0;
const STRESS: usize = 1;
const HEAT_FLUX: usize = 2;
const FOURTH_MOMENT: usize = 3;
const FAST_PARTICLES: usize = 4;

/// The name of the test in the article.
pub const TITLE: &str = "One map of the error";

/// The gas of the test.
pub const GAS: &str = "Maxwell molecules";

/// What the test runs with, unless the request says otherwise.
pub fn settings() -> Settings {
    Settings {
        particles: 50_000,
        runs: 16,
        seed: 1,
        collision_fractions: steps_of_every_comparison(),
        methods: methods_of_every_comparison(),
        // One step: there is no time to give.
        time: 1.0,
        beam_share: 0.1,
        beam_speed: 4.0,
    }
}

pub fn run(request: &Request) -> Result<TestResult, String> {
    let settings = request.settings(settings())?;
    let gas = MaxwellMolecules::new(1.0);
    let bkw = Bkw::from_the_farthest();
    let beam = particles_of_the_beam(&settings);
    let of_the_beam = [settings.beam_speed, 0.0, 0.0];
    let cases = settings.cases();

    // The fast particles of the BKW solution at its start and in
    // equilibrium, and what the exact solution leaves of the way between
    // them after a step.
    let fast_at_the_start = bkw.share_beyond(FAST, 0.0);
    let fast_in_equilibrium = share_of_a_maxwellian_beyond(FAST);
    let way_of_the_fast = fast_in_equilibrium - fast_at_the_start;
    let exact_left = |quantity: usize, zeta: f64| {
        if quantity == FAST_PARTICLES {
            (fast_in_equilibrium - bkw.share_beyond(FAST, zeta)) / way_of_the_fast
        } else {
            exp(-QUANTITIES[quantity].1 * zeta)
        }
    };

    // What one step left of each quantity, for each case, in each run.
    let mut left: Vec<[Vec<f64>; 5]> = vec![Default::default(); cases.len()];
    let mut tallies = vec![Tally::new(); cases.len()];

    for seed in settings.seeds() {
        // The gas of each quantity. The last two are of the same gas.
        let mut starts: Vec<Vec<Vector>> = Vec::with_capacity(4);
        starts.push(a_beam_in_a_gas(
            settings.particles,
            beam,
            of_the_beam,
            SPREAD_OF_THE_BEAM,
            &mut stream(seed, &[1]),
        ));
        let mut hotter_along_x =
            gas_at_rest(settings.particles, [2.2, 0.4, 0.4], &mut stream(seed, &[2]));
        bring_to_rest_at_unit_temperature(&mut hotter_along_x);
        starts.push(hotter_along_x);
        starts.push(gas_with_a_heat_flux(
            settings.particles,
            &mut stream(seed, &[3]),
        ));
        let mut far_from_equilibrium = bkw_gas(
            settings.particles,
            bkw.k_at_the_start,
            &mut stream(seed, &[4]),
        );
        bring_to_rest_at_unit_temperature(&mut far_from_equilibrium);
        starts.push(far_from_equilibrium);

        for (case, &(method, zeta)) in cases.iter().enumerate() {
            for (which, start) in starts.iter().enumerate() {
                let mut rng = stream_of(seed, method, zeta, which as u64);
                let mut velocities = start.clone();
                let report = Scheme::new(method, zeta)
                    .collide(&mut velocities, zeta, &gas, &mut rng)
                    .map_err(|refused| refused.to_string())?;
                tallies[case].add(&report);
                match which {
                    BEAM => {
                        left[case][BEAM].push(share_not_yet_collided(&velocities, start, beam));
                    }
                    STRESS => {
                        left[case][STRESS].push(anisotropy(&velocities) / anisotropy(start));
                    }
                    HEAT_FLUX => {
                        left[case][HEAT_FLUX].push(heat_flux(&velocities) / heat_flux(start));
                    }
                    _ => {
                        // The fourth moment, as its distance from the one
                        // that the gas has in equilibrium.
                        let in_equilibrium = fourth_moment_in_equilibrium(start);
                        left[case][FOURTH_MOMENT].push(
                            (in_equilibrium - fourth_moment(&velocities))
                                / (in_equilibrium - fourth_moment(start)),
                        );
                        // The fast particles, by how many the step added:
                        // the way from the start to equilibrium is taken
                        // from the exact solution, so that a run with few
                        // fast particles is not divided by its own
                        // scatter.
                        let added = share_beyond(&velocities, FAST) - share_beyond(start, FAST);
                        left[case][FAST_PARTICLES].push(1.0 - added / way_of_the_fast);
                    }
                }
            }
        }
    }

    let curves = cases
        .iter()
        .enumerate()
        .map(|(case, &(method, zeta))| {
            let points = QUANTITIES
                .iter()
                .enumerate()
                .map(|(which, &(name, rate))| {
                    let exact = exact_left(which, zeta);
                    let predicted = match (which, method.order()) {
                        (FAST_PARTICLES, None) => exact,
                        (FAST_PARTICLES, Some(order)) => {
                            (fast_in_equilibrium - bkw.share_beyond_by_order(FAST, zeta, order))
                                / way_of_the_fast
                        }
                        _ => method.leaves(rate * zeta),
                    };
                    let off: Vec<f64> = left[case][which].iter().map(|l| l - exact).collect();
                    Point {
                        x: rate,
                        quantity: Some(name.to_string()),
                        measured: Measured::of(&left[case][which]),
                        exact,
                        predicted: Some(predicted),
                        off: Measured::of(&off),
                        pairs_for_each_particle: None,
                    }
                })
                .collect();
            Curve {
                quantity: LEFT.to_string(),
                method,
                label: method.label(),
                collision_fraction: Some(zeta),
                longest_step: method.longest_step(),
                points,
                counted: Counted::from(&tallies[case]),
            }
        })
        .collect();

    // Eq. (34) for each method that has an order, at each step: the error
    // of one step against the rate of relaxation.
    let rates = evenly(0.0, 1.1, 111);
    let lines = cases
        .iter()
        .filter(|(method, _)| method.order().is_some())
        .map(|&(method, zeta)| Line {
            name: "the error of one step, Eq. (34)".to_string(),
            quantity: None,
            method: Some(method),
            collision_fraction: Some(zeta),
            y: rates
                .iter()
                .map(|&rate| method.leaves(rate * zeta) - exp(-rate * zeta))
                .collect(),
            x: rates.clone(),
        })
        .collect();

    let mut parameters = BTreeMap::from([
        ("beam_share".to_string(), settings.beam_share),
        ("beam_speed".to_string(), settings.beam_speed),
        ("k_at_the_start".to_string(), bkw.k_at_the_start),
        ("fast_beyond".to_string(), FAST),
    ]);
    for (name, rate) in QUANTITIES {
        parameters.insert(format!("rate of {name}"), rate);
    }

    let mut result = TestResult {
        test: 4,
        title: TITLE.to_string(),
        gas: GAS.to_string(),
        version: env!("CARGO_PKG_VERSION").to_string(),
        x: "the rate at which the quantity relaxes, in units of the collision rate".to_string(),
        particles: settings.particles,
        seeds: settings.seeds(),
        parameters,
        curves,
        lines,
        cells_large_enough: true,
        notes: vec![
            "The error of a step is what the step left, less what the collision equation leaves: \
             the field named off."
                .to_string(),
            "The fast particles do not relax at one rate, and Eq. (34) is not their error. They \
             are put at a sixth of the collision rate and measured against the exact solution; \
             what a method is to give is the series of that solution up to its order. A step \
             adds so few fast particles that their error is below the scatter of these runs."
                .to_string(),
        ],
    };
    result.judge_the_cells();
    debug_assert!(
        result
            .curves
            .iter()
            .all(|curve| curve.method != Method::ExactWeights || curve.points.len() == 5)
    );
    Ok(result)
}
