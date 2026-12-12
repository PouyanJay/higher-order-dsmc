//! Test 10: a wall set suddenly in motion.
//!
//! A gas at rest over a flat wall at its own temperature. At the time zero
//! the wall starts to slide along itself, and the motion spreads into the
//! gas. Far above the wall is a mirror, which the motion does not reach
//! in the time of the run. Measured: the velocity of the gas at each
//! height at three times, a quarter, a half and the whole of the run, and
//! the momentum that the wall has given the gas by then. Every number is
//! the mean of many runs.
//!
//! Against: the spreading of momentum by viscosity, which is known in
//! closed form, and the same run at a step so short that the method no
//! longer matters, made with Bird's scheme.
//!
//! # The closed form
//!
//! A gas of the kinematic viscosity `ν` over a wall that it slips past,
//! `u = U + ℓ ∂u/∂x` at the wall, with `ℓ` the slip length:
//!
//! ```text
//! u / U = erfc(η) - exp(x/ℓ + νt/ℓ²) erfc(η + √(νt)/ℓ),    η = x / 2√(νt),
//! ```
//!
//! and the momentum of the gas over the wall, for a unit of its density
//! and of the speed of the wall,
//!
//! ```text
//! 2 √(νt/π) - ℓ (1 - exp(νt/ℓ²) erfc(√(νt)/ℓ)).
//! ```
//!
//! The first terms are the gas that sticks to the wall. The slip length
//! is not taken from a theory: it is the one that the sheared gas of
//! Test 5 has at a very short step, [`SLIP_OF_MAXWELL_MOLECULES`]. The
//! closed form holds once the moving layer is many mean free paths thick.
//!
//! # What a method is to give
//!
//! The same closed form with the viscosity that the method has at its
//! step, [`coefficient_by_the_step`], and a slip length that is longer or
//! shorter by as much. That is what a method gives by the error of its
//! collision step and of taking flight and collisions in turn in a steady
//! flow. What is left over is the error of the splitting in a flow that
//! changes, and the test is run with both splittings to show it.
//!
//! The closed form itself is a little off, for every method alike: a gas
//! of molecules does not slip from the first moment as it does in a steady
//! shear, and in its first mean collision times the wall gives it less
//! than the closed form says (3% less by `t = 25` and 1% less by
//! `t = 100`, at any wall speed). So what a method is to give is set from
//! the run at a very short step, moved by as much as the closed form moves
//! from the viscosity of the theory to that of the step of the method.

use std::collections::BTreeMap;
use std::f64::consts::PI;

use hdsmc::Tally;
use hdsmc::math::exp;
use hdsmc::planes::{DiffuseWall, Ends, Planes, Refused, Side, Wall};

use crate::flow::{
    DENSITY, Gas, MEAN_FREE_PATH, Turns, coefficient_by_the_step, notes_on_what_is_left_out,
    runs_of_every_case,
};
use crate::method::{InCells, Kept, Method};
use crate::request::{
    Flow, Request, methods_of_every_comparison, steps_of_every_comparison, stream, stream_of,
};
use crate::result::{Counted, Curve, Line, Measured, Point, TestResult, evenly};
use crate::test_5::HEATED;

pub const TITLE: &str = "A wall set suddenly in motion";
pub const GAS: &str = "Maxwell molecules";

/// The slip length of Maxwell molecules at a wall that sends every
/// molecule back with its own temperature and velocity, in the units of
/// the tests: measured in the sheared gas of Test 5 at a very short step,
/// 2.81 ± 0.02 in 32 runs (1.76 mean free paths, and 0.995 ± 0.007 of
/// `μ √(2kT/m) / p`).
pub const SLIP_OF_MAXWELL_MOLECULES: f64 = 2.81;

/// The same for hard spheres: 1.76 ± 0.03 in 32 runs (1.10 mean free
/// paths). The linearised Boltzmann equation has 1.2540 √π/2 mean free
/// paths, which is 1.773 (Ohwada, Sone and Aoki 1989).
pub const SLIP_OF_HARD_SPHERES: f64 = 1.76;

/// The same for the variable hard spheres of Tests 9 and 11: 2.22 ± 0.02
/// in 24 runs (1.39 mean free paths, and 0.983 ± 0.009 of `μ √(2kT/m) / p`).
pub const SLIP_OF_VARIABLE_HARD_SPHERES: f64 = 2.22;

/// The parts of the run at which the gas is looked at.
const LOOKED_AT: [f64; 3] = [0.25, 0.5, 1.0];

/// The width of the layers in which the velocity is taken.
const LAYER: f64 = 2.0;

/// What the test runs with, unless the request says otherwise: sized for
/// the runs that the article shows, which take minutes on a laptop.
pub fn settings() -> Flow {
    Flow {
        particles: 175_000,
        runs: 64,
        seed: 1,
        collision_fractions: steps_of_every_comparison(),
        methods: methods_of_every_comparison(),
        time: 100.0,
        settle: 0.0,
        cells: 350,
        length: 70.0,
        gas: Gas::MaxwellMolecules,
        wall_speed: 0.5,
        wall_temperatures: [1.0, 1.0],
        turns: vec![Turns::InTurn, Turns::Strang],
        short_step: 0.05,
        beam_share: 0.1,
        beam_speed: 4.0,
        wave_runs: 0,
        wave_length: 100.0,
        radii: [1.0, 2.0],
        wall_speeds: vec![1.0],
        height: 1.0,
        layers: 1,
    }
}

/// The slip length of a gas.
pub fn slip_of(gas: Gas) -> f64 {
    match gas {
        Gas::MaxwellMolecules => SLIP_OF_MAXWELL_MOLECULES,
        Gas::HardSpheres => SLIP_OF_HARD_SPHERES,
        Gas::VariableHardSpheres => SLIP_OF_VARIABLE_HARD_SPHERES,
    }
}

/// `exp(a) erfc(z)` where `a` is no more than `z²`, also where the first
/// is too large and the second too small to be multiplied.
fn exp_times_erfc(a: f64, z: f64) -> f64 {
    if z < 20.0 {
        exp(a) * libm::erfc(z)
    } else {
        // erfc(z) = e^{-z²} / (z √π) (1 - 1/2z² + ...).
        exp(a - z * z) / (z * PI.sqrt()) * (1.0 - 0.5 / (z * z))
    }
}

/// The velocity of the gas at the height `x` and the time `time`, over
/// that of the wall.
pub fn velocity_over_a_sliding_wall(x: f64, time: f64, viscosity: f64, slip: f64) -> f64 {
    let spread = (viscosity * time).sqrt();
    let eta = 0.5 * x / spread;
    if slip <= 0.0 {
        return libm::erfc(eta);
    }
    let behind = spread / slip;
    libm::erfc(eta) - exp_times_erfc(x / slip + behind * behind, eta + behind)
}

/// The momentum of the gas over the wall at the time `time`, for a unit of
/// its density and of the speed of the wall.
pub fn momentum_over_a_sliding_wall(time: f64, viscosity: f64, slip: f64) -> f64 {
    let spread = (viscosity * time).sqrt();
    let sticking = 2.0 * spread / PI.sqrt();
    if slip <= 0.0 {
        return sticking;
    }
    let behind = spread / slip;
    sticking - slip * (1.0 - exp_times_erfc(behind * behind, behind))
}

/// What one run measured at one of its times.
struct Look {
    time: f64,
    /// The momentum along the wall that the gas has been given, for a unit
    /// of area of the wall.
    momentum: f64,
    /// The mean velocity along the wall of the particles of each layer.
    velocity: Vec<f64>,
}

struct Run {
    looks: Vec<Look>,
    tally: Tally,
}

/// The number of layers, and of cells in each.
fn layers_of(flow: &Flow) -> (usize, usize) {
    let width = flow.length / flow.cells as f64;
    let cells_of_a_layer = ((LAYER / width).round() as usize).clamp(1, flow.cells);
    (flow.cells.div_ceil(cells_of_a_layer), cells_of_a_layer)
}

fn one_run(flow: &Flow, turns: Turns, method: Method, zeta: f64, seed: u64) -> Result<Run, String> {
    let gas = flow.gas.model(HEATED * flow.wall_temperatures[0]);
    let time_step = gas.time_step(zeta);
    let ends = Ends::Walls(
        Wall::Diffuse(DiffuseWall::sliding(
            flow.wall_temperatures[0],
            flow.wall_speed,
        )),
        Wall::Specular,
    );
    let per_particle = flow.length / flow.particles as f64;
    let mut planes: Planes<Kept> =
        Planes::new(flow.length, flow.cells, ends, per_particle).with_density(DENSITY);
    let temperature = flow.wall_temperatures[0];
    planes.fill(
        flow.particles,
        |_| ([0.0; 3], temperature),
        &mut stream(seed, &[3]),
    );

    let mut scheme = InCells::new(method, zeta);
    let mut rng = stream_of(seed, method, zeta, 3 + turns as u64);
    let (layers, cells_of_a_layer) = layers_of(flow);
    let mut looks = Vec::with_capacity(LOOKED_AT.len());
    let mut step = 0;
    for part in LOOKED_AT {
        let at = ((part * flow.time / time_step).round() as usize).max(step + 1);
        while step < at {
            planes
                .advance(&mut scheme, &gas, time_step, turns.splitting(), &mut rng)
                .map_err(|refused: Refused| refused.to_string())?;
            step += 1;
        }
        let (mut sums, mut counts) = (vec![0.0; layers], vec![0.0_f64; layers]);
        for (&position, velocity) in planes.positions().iter().zip(planes.velocities()) {
            let layer = planes.cell_of(position) / cells_of_a_layer;
            sums[layer] += velocity[1];
            counts[layer] += 1.0;
        }
        looks.push(Look {
            time: step as f64 * time_step,
            // What the wall was given, it took from the gas.
            momentum: -planes.exchange(Side::Low).momentum[1] * per_particle,
            velocity: sums
                .iter()
                .zip(&counts)
                .map(|(sum, count)| sum / count.max(1.0))
                .collect(),
        });
    }
    Ok(Run {
        looks,
        tally: planes.tally().clone(),
    })
}

/// A method at a step with a splitting, and whether it is the run at a
/// very short step.
#[derive(Debug, Clone, Copy)]
struct Case {
    method: Method,
    zeta: f64,
    turns: Turns,
    at_a_very_short_step: bool,
}

pub fn run(request: &Request) -> Result<TestResult, String> {
    let flow = request.flow(settings())?;
    let seeds = flow.seeds();
    let gas = flow.gas;
    let viscosity = gas.viscosity();
    let slip = slip_of(gas);
    let step_of_unit_fraction = gas.model(HEATED * flow.wall_temperatures[0]).time_step(1.0);
    let by_the_step = |method: Method, zeta: f64| {
        coefficient_by_the_step(
            method,
            zeta * step_of_unit_fraction / gas.time_of_the_stress(),
        )
    };

    let mut cases: Vec<Case> = Vec::new();
    for &turns in &flow.turns {
        for (method, zeta) in flow.cases() {
            cases.push(Case {
                method,
                zeta,
                turns,
                at_a_very_short_step: false,
            });
        }
    }
    if flow.short_step > 0.0 {
        cases.push(Case {
            method: Method::Bird,
            zeta: flow.short_step,
            turns: Turns::Strang,
            at_a_very_short_step: true,
        });
    }

    let made = runs_of_every_case(cases.len(), &seeds, |case, seed| {
        let case = cases[case];
        one_run(&flow, case.turns, case.method, case.zeta, seed)
    });

    let (layers, cells_of_a_layer) = layers_of(&flow);
    let width = flow.length / flow.cells as f64;
    let height_of = |layer: usize| {
        let from = (layer * cells_of_a_layer) as f64 * width;
        let to = (((layer + 1) * cells_of_a_layer).min(flow.cells)) as f64 * width;
        0.5 * (from + to)
    };
    // The closed form, as the mean over a layer.
    let over_a_layer = |layer: usize, time: f64, viscosity: f64, slip: f64| {
        const PLACES: usize = 8;
        let from = (layer * cells_of_a_layer) as f64 * width;
        let to = (((layer + 1) * cells_of_a_layer).min(flow.cells)) as f64 * width;
        (0..PLACES)
            .map(|place| {
                let x = from + (to - from) * (place as f64 + 0.5) / PLACES as f64;
                velocity_over_a_sliding_wall(x, time, viscosity, slip)
            })
            .sum::<f64>()
            / PLACES as f64
    };

    // The run at a very short step: what the gas itself does, with the
    // little that the closed form leaves out. What a method is to give is
    // set from it, moved by as much as the closed form moves with the
    // viscosity and the slip of the step of the method.
    struct Reference {
        /// The viscosity of its step, over that of the theory.
        factor: f64,
        /// At each look: the time, the momentum over that of the closed
        /// form, and the velocity of each layer over that of the wall.
        looks: Vec<(f64, f64, Vec<f64>)>,
    }
    let reference: Option<Reference> = cases.iter().zip(&made).find_map(|(case, runs)| {
        let runs = runs.as_ref().ok().filter(|_| case.at_a_very_short_step)?;
        let mean = |of: &dyn Fn(&Run) -> f64| runs.iter().map(of).sum::<f64>() / runs.len() as f64;
        Some(Reference {
            factor: by_the_step(case.method, case.zeta),
            looks: (0..LOOKED_AT.len())
                .map(|look| {
                    let time = runs[0].looks[look].time;
                    let closed =
                        flow.wall_speed * momentum_over_a_sliding_wall(time, viscosity, slip);
                    (
                        time,
                        mean(&|run| run.looks[look].momentum) / closed,
                        (0..layers)
                            .map(|layer| {
                                mean(&|run| run.looks[look].velocity[layer]) / flow.wall_speed
                            })
                            .collect(),
                    )
                })
                .collect(),
        })
    });

    let mut curves = Vec::new();
    let mut refused = Vec::new();
    for (case, runs) in cases.iter().zip(&made) {
        let runs = match runs {
            Ok(runs) => runs,
            Err(why) => {
                refused.push((
                    case.method,
                    case.zeta,
                    format!("{}: {why}", case.turns.name()),
                ));
                continue;
            }
        };
        let mut tally = Tally::new();
        runs.iter().for_each(|run| tally.add_tally(&run.tally));
        let counted = Counted::from(&tally);
        let how = if case.at_a_very_short_step {
            "at a very short step".to_string()
        } else {
            case.turns.name().to_string()
        };
        let factor = by_the_step(case.method, case.zeta);
        let curve = |quantity: String, points: Vec<Point>| Curve {
            quantity,
            method: case.method,
            label: case.method.label(),
            collision_fraction: Some(case.zeta),
            longest_step: case.method.longest_step(),
            points,
            counted: counted.clone(),
        };

        // The momentum of the gas, over that of the closed form.
        let points = (0..LOOKED_AT.len())
            .map(|look| {
                let time = runs[0].looks[look].time;
                let closed = flow.wall_speed * momentum_over_a_sliding_wall(time, viscosity, slip);
                let ratios: Vec<f64> = runs
                    .iter()
                    .map(|run| run.looks[look].momentum / closed)
                    .collect();
                let off: Vec<f64> = ratios.iter().map(|ratio| ratio - 1.0).collect();
                Point {
                    x: time,
                    quantity: None,
                    measured: Measured::of(&ratios),
                    exact: 1.0,
                    predicted: Some({
                        let over_the_closed_form = |time: f64, factor: f64| {
                            momentum_over_a_sliding_wall(time, viscosity * factor, slip * factor)
                                / momentum_over_a_sliding_wall(time, viscosity, slip)
                        };
                        match &reference {
                            Some(reference) if !case.at_a_very_short_step => {
                                let (at, measured, _) = &reference.looks[look];
                                measured + over_the_closed_form(time, factor)
                                    - over_the_closed_form(*at, reference.factor)
                            }
                            _ => over_the_closed_form(time, factor),
                        }
                    }),
                    off: Measured::of(&off),
                    pairs_for_each_particle: None,
                }
            })
            .collect();
        curves.push(curve(
            format!(
                "the momentum that the wall has given the gas, over that of the closed form, {how}"
            ),
            points,
        ));

        // The velocity of the gas at each height.
        for look in 0..LOOKED_AT.len() {
            let time = runs[0].looks[look].time;
            let points = (0..layers)
                .map(|layer| {
                    let exact = over_a_layer(layer, time, viscosity, slip);
                    let velocities: Vec<f64> = runs
                        .iter()
                        .map(|run| run.looks[look].velocity[layer] / flow.wall_speed)
                        .collect();
                    let off: Vec<f64> = velocities.iter().map(|u| u - exact).collect();
                    Point {
                        x: height_of(layer),
                        quantity: None,
                        measured: Measured::of(&velocities),
                        exact,
                        predicted: Some({
                            let closed = |time: f64, factor: f64| {
                                over_a_layer(layer, time, viscosity * factor, slip * factor)
                            };
                            match &reference {
                                Some(reference) if !case.at_a_very_short_step => {
                                    let (at, _, measured) = &reference.looks[look];
                                    measured[layer] + closed(time, factor)
                                        - closed(*at, reference.factor)
                                }
                                _ => closed(time, factor),
                            }
                        }),
                        off: Measured::of(&off),
                        pairs_for_each_particle: None,
                    }
                })
                .collect();
            curves.push(curve(
                format!(
                    "the velocity of the gas, over that of the wall, at {} of the run, {how}",
                    ["a quarter", "a half", "the end"][look]
                ),
                points,
            ));
        }
    }
    if curves.is_empty() {
        return Err(match refused.first() {
            Some((_, _, why)) => format!("every run was refused: {why}"),
            None => "no method takes a step that is asked for".to_string(),
        });
    }

    let heights = evenly(0.0, flow.length, 141);
    let lines = LOOKED_AT
        .iter()
        .zip(["a quarter", "a half", "the end"])
        .map(|(part, name)| {
            let time = part * flow.time;
            Line {
                name: format!("the closed form at {name} of the run"),
                quantity: Some("the velocity of the gas, over that of the wall".to_string()),
                method: None,
                collision_fraction: None,
                y: heights
                    .iter()
                    .map(|&x| velocity_over_a_sliding_wall(x, time, viscosity, slip))
                    .collect(),
                x: heights.clone(),
            }
        })
        .collect();

    let mut notes = vec![
        format!(
            "The gas is {}: its kinematic viscosity is {viscosity:.6} and its slip length \
             {slip}, the one that the sheared gas of Test 5 has at a very short step. A step of \
             the collision fraction ζ is {step_of_unit_fraction:.4} ζ mean collision times long.",
            gas.name()
        ),
        format!(
            "At the end of the run the moving layer is {:.1} mean free paths thick, √(νt), and \
             the mirror is {:.1} of those thicknesses above the wall.",
            (viscosity * flow.time).sqrt() / MEAN_FREE_PATH,
            flow.length / (viscosity * flow.time).sqrt(),
        ),
        format!(
            "The velocity is the mean over layers {:.2} wide, and so are both answers.",
            cells_of_a_layer as f64 * width
        ),
        "The closed form is for a gas that slips at the wall from the first moment as it does in \
         a steady shear. A gas of molecules takes a mean collision time or two to come to that, \
         and the wall has given it a few percent less than the closed form early in the run and \
         about one percent less at the end, for every method and at every wall speed alike."
            .to_string(),
        if reference.is_some() {
            "What a method is to give is therefore set from the run at a very short step: what \
             that run measured, moved by as much as the closed form moves with the viscosity \
             and the slip of the step of the method. For the run at a very short step itself it \
             is the closed form."
                .to_string()
        } else {
            "What a method is to give is the closed form with the viscosity and the slip of its \
             step: there is no run at a very short step to set it from."
                .to_string()
        },
    ];
    notes.extend(notes_on_what_is_left_out(&flow.left_out(), &refused));

    let mut result = TestResult {
        test: 10,
        title: TITLE.to_string(),
        gas: gas.name().to_string(),
        version: env!("CARGO_PKG_VERSION").to_string(),
        x: "the time for the momentum, and the height over the wall for the velocity".to_string(),
        particles: flow.particles,
        seeds,
        parameters: BTreeMap::from([
            ("length".to_string(), flow.length),
            ("cells".to_string(), flow.cells as f64),
            (
                "particles_of_a_cell".to_string(),
                flow.particles_of_a_cell(),
            ),
            ("time".to_string(), flow.time),
            ("wall_speed".to_string(), flow.wall_speed),
            ("short_step".to_string(), flow.short_step),
            ("mean_free_path".to_string(), MEAN_FREE_PATH),
            ("viscosity_of_the_theory".to_string(), viscosity),
            ("slip".to_string(), slip),
            (
                "time_step_of_unit_collision_fraction".to_string(),
                step_of_unit_fraction,
            ),
            (
                "width_of_a_layer".to_string(),
                cells_of_a_layer as f64 * width,
            ),
        ]),
        curves,
        lines,
        cells_large_enough: true,
        notes,
    };
    result.judge_the_cells();
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[track_caller]
    fn assert_close(actual: f64, expected: f64, tolerance: f64) {
        assert!(
            (actual - expected).abs() <= tolerance,
            "{actual} is not within {tolerance} of {expected}"
        );
    }

    #[test]
    fn the_closed_form_keeps_the_slip_at_the_wall_and_spreads_as_the_viscosity_says() {
        let (viscosity, slip, time) = (2.0, 2.8, 50.0);
        let u = |x: f64| velocity_over_a_sliding_wall(x, time, viscosity, slip);
        // At the wall the gas is slower than the wall by the slip length
        // times its gradient: u = 1 + ℓ du/dx.
        let h = 1e-5;
        let gradient = (u(h) - u(0.0)) / h;
        assert_close(u(0.0), 1.0 + slip * gradient, 1e-4);
        // It obeys the equation of the spreading: du/dt = ν d²u/dx².
        let at = |x: f64, time: f64| velocity_over_a_sliding_wall(x, time, viscosity, slip);
        let (x, d) = (7.0, 1e-3);
        let in_time = (at(x, time + d) - at(x, time - d)) / (2.0 * d);
        let in_space = (at(x + d, time) - 2.0 * at(x, time) + at(x - d, time)) / (d * d);
        assert_close(in_time, viscosity * in_space, 1e-7);
        // The momentum is the velocity added up over the heights.
        let steps = 200_000;
        let sum: f64 = (0..steps).map(|i| u((i as f64 + 0.5) * 2e-3)).sum::<f64>() * 2e-3;
        assert_close(
            sum,
            momentum_over_a_sliding_wall(time, viscosity, slip),
            1e-6,
        );
        // Without slip it is the gas that sticks: erfc, and 2√(νt/π).
        assert_close(
            velocity_over_a_sliding_wall(5.0, time, viscosity, 0.0),
            libm::erfc(0.25),
            1e-15,
        );
        assert_close(
            momentum_over_a_sliding_wall(time, viscosity, 0.0),
            2.0 * (100.0 / PI).sqrt(),
            1e-12,
        );
        // A slip so short that the two parts cannot be multiplied.
        let short = velocity_over_a_sliding_wall(1.0, time, viscosity, 0.01);
        assert_close(
            short,
            velocity_over_a_sliding_wall(1.01, time, viscosity, 0.0),
            2e-5,
        );
    }
}
