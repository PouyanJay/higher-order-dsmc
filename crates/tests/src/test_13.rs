//! Test 13: two gases left to mix.
//!
//! A closed tube with argon in one half and helium in the other, at one
//! pressure and one temperature. At the time zero the wall between them
//! is taken away. Measured: how far each gas has spread into the other,
//! as the first mode of the share of argon along the tube, and the share
//! of argon along the tube at three times. Against: the solution of the
//! equation of diffusion, with the diffusion coefficient of Test 7.
//!
//! # The equation of diffusion
//!
//! The two gases stay at one pressure and one temperature, so the number
//! density `n` of the two together is the same along the tube, and the
//! share of argon among the molecules, `c`, obeys
//!
//! ```text
//! ∂c/∂t = ∂/∂x (D ∂c/∂x),    D = kT / (n m_r κ₁₂),
//! ```
//!
//! with no flow through the ends. For Maxwell molecules `D` does not
//! depend on the share, and a difference of temperature drives no
//! diffusion. From argon in `x < L/2` and helium in `x > L/2`,
//!
//! ```text
//! c = 1/2 + Σ a_k cos(kπx/L) exp(-D (kπ/L)² t),    a_k = (2/kπ) sin(kπ/2).
//! ```
//!
//! The first mode, `a₁(t) = (2/L) ∫ c cos(πx/L) dx`, is `(2/π)` times an
//! exponential from the first moment on, and it is measured without
//! cells: the mean of `cos(πx/L)` over the atoms of argon, less that over
//! the atoms of helium, halved. The rate of its decay gives the diffusion
//! coefficient that the gas of a run has, `D = -(L/π)² d ln a₁ / dt`.
//!
//! # The gas sloshes
//!
//! Helium is the lighter and the faster, and goes into the argon before
//! the argon goes into it. The pressure rises in the argon and falls in
//! the helium, by a part `D / (L c)` with `c` the speed of sound, and the
//! gas of the tube swings from end to end as a sound wave for the whole
//! of the run, the wall between the gases with it. The tube of the test
//! is hundreds of mean free paths long, not millions as a tube of glass
//! is, and the swing is a part in a hundred of the number density
//! (the first mode of the number density, in the result, shows it).
//!
//! So a place along the tube is counted in atoms and not in length: `x/L`
//! is the share of all the atoms that are before the place. The swing
//! moves the atoms and not their order, and counted so the equation of
//! diffusion holds as it stands, to the first power of the swing.
//!
//! # What a method is to give
//!
//! The drift between the two gases decays at the rate
//! `ν = κ₁₂ n (c m₁ + (1 - c) m₂) / (m₁ + m₂)`, ten times faster in argon
//! than in helium, and a step leaves of it what the method leaves at
//! `ν Δt` (Test 7). In a flow the drift is made anew in every step, and
//! the method diffuses with the coefficient `D` times
//! [`coefficient_by_the_step`] at `ν Δt`, which now depends on the share:
//! the equation of diffusion is solved with that coefficient
//! ([`diffusion`]), and its first mode is read as the measured one is.
//!
//! # The step
//!
//! The collision fraction of a cell is largest where an atom of one gas
//! is among the other: it meets others at the rate `κ₁₂ n` there, and the
//! bounds of the cell are levelled to it. A step of the collision
//! fraction `ζ` of this test is `Δt = ζ / κ₁₂`, so that `ζ` is the
//! largest collision fraction of a cell of the mean number density.

use std::collections::BTreeMap;
use std::f64::consts::PI;

use hdsmc::Tally;
use hdsmc::math::{exp, ln};
use hdsmc::planes::{Ends, Planes, Refused, Wall};
use libm::{cos, sin};

use crate::flow::{
    DENSITY, Gas, Turns, coefficient_by_the_step, notes_on_what_is_left_out, runs_of_every_case,
    slope,
};
use crate::method::{InCells, Kept, Method};
use crate::mixture::{ARGON, HELIUM, diffusion_coefficient, masses, maxwell_molecules, rates};
use crate::request::{
    Flow, Request, methods_of_every_comparison, steps_of_every_comparison, stream, stream_of,
};
use crate::result::{Counted, Curve, Line, Measured, Point, TestResult, evenly};

pub const TITLE: &str = "Two gases left to mix";
pub const GAS: &str = "argon and helium";

pub(crate) const MODE: &str = "the first mode of the share of argon";
pub(crate) const LEVEL: &str = "the first mode of the number density";
pub(crate) const SHARE: &str = "the share of argon";
pub(crate) const COEFFICIENT: &str = "the diffusion coefficient, over that of the gas";

/// How often a run is looked at, evenly over its time.
pub const LOOKS: usize = 40;

/// The looks at which the share of argon is taken along the tube: a
/// quarter, a half and the end of the run.
pub const ALONG_THE_TUBE: [usize; 3] = [LOOKS / 4, LOOKS / 2, LOOKS];

/// The diffusion coefficient is read from the first mode after this part
/// of the run: before it the two gases have only begun to meet.
pub const READ_FROM: f64 = 0.2;

/// The layers along the tube that the share of argon is taken in, at the
/// most.
pub const LAYERS: usize = 40;

/// The cells that the equation of diffusion is solved on.
const PLACES: usize = 200;

/// What the test runs with, unless the request says otherwise: sized for
/// the runs that the article shows, which take minutes on a laptop.
pub fn settings() -> Flow {
    Flow {
        particles: 160_000,
        runs: 16,
        seed: 1,
        collision_fractions: steps_of_every_comparison(),
        methods: methods_of_every_comparison(),
        time: 4800.0,
        settle: 0.0,
        cells: 200,
        length: 400.0,
        gas: Gas::MaxwellMolecules,
        wall_speed: 0.5,
        wall_temperatures: [1.0, 1.0],
        turns: vec![Turns::Strang],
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

/// The rate at which the drift between the two gases decays where argon
/// is the share `argon` of the molecules, at unit number density.
pub fn rate_of_the_drift_at(argon: f64) -> f64 {
    crate::mixture::rate_of_the_drift(argon)
}

/// The share of argon along a closed tube, by the equation of diffusion
/// with a coefficient that may depend on the share.
#[derive(Debug, Clone, PartialEq)]
pub struct Diffused {
    /// The first mode of the share, `(2/L) ∫ c cos(πx/L) dx`.
    pub mode: f64,
    /// The share in each of the cells that the equation is solved on,
    /// evenly along the tube.
    pub share: Vec<f64>,
}

impl Diffused {
    /// The mean share between the parts `from` and `to` of the length of
    /// the tube.
    pub fn between(&self, from: f64, to: f64) -> f64 {
        let places = self.share.len() as f64;
        let (mut sum, mut weight) = (0.0, 0.0);
        for (place, &share) in self.share.iter().enumerate() {
            let (low, high) = (place as f64 / places, (place + 1) as f64 / places);
            let within = (high.min(to) - low.max(from)).max(0.0);
            sum += within * share;
            weight += within;
        }
        sum / weight
    }
}

/// Solves `∂c/∂τ = ∂/∂ξ (C(c) ∂c/∂ξ)` on `0 < ξ < 1` with no flow through
/// the ends, from `c = 1` in the first half and `c = 0` in the second,
/// and gives the share at each of `times`, which are in order. `ξ` is the
/// place over the length of the tube, `τ = D t / L²`, and `coefficient`
/// is `C`: the diffusion coefficient at a share, over `D`.
///
/// On 200 cells, with the flow between two cells taken at the mean
/// of their shares, and steps in time short enough that the answer has
/// four digits and more.
pub fn diffusion(coefficient: impl Fn(f64) -> f64, times: &[f64]) -> Vec<Diffused> {
    let width = 1.0 / PLACES as f64;
    let largest = (0..=20)
        .map(|part| coefficient(part as f64 / 20.0))
        .fold(1.0, f64::max);
    let step = 0.2 * width * width / largest;
    let mut share: Vec<f64> = (0..PLACES)
        .map(|place| if place < PLACES / 2 { 1.0 } else { 0.0 })
        .collect();
    let mut flows = vec![0.0; PLACES + 1];
    let mut time = 0.0;
    let mut given = Vec::with_capacity(times.len());
    for &at in times {
        while time + 0.5 * step < at {
            for face in 1..PLACES {
                let (before, after) = (share[face - 1], share[face]);
                flows[face] = coefficient(0.5 * (before + after)) * (before - after) / width;
            }
            for place in 0..PLACES {
                share[place] += step * (flows[place] - flows[place + 1]) / width;
            }
            time += step;
        }
        let mode = 2.0
            * share
                .iter()
                .enumerate()
                .map(|(place, &share)| share * cos(PI * (place as f64 + 0.5) * width))
                .sum::<f64>()
            * width
            // The mean of the cosine over a cell, and not its middle.
            * (2.0 * PLACES as f64 / PI)
            * sin(PI * 0.5 * width);
        given.push(Diffused {
            mode,
            share: share.clone(),
        });
    }
    given
}

/// What one run measured at one of its looks.
struct Look {
    time: f64,
    /// The mean of `cos(πx/L)` over the atoms of argon, less that over the
    /// atoms of helium, halved.
    mode: f64,
    /// The mean of `cos(πx/L)` over all the atoms.
    level: f64,
    /// The share of argon in each layer, at the looks along the tube.
    share: Vec<f64>,
}

struct Run {
    looks: Vec<Look>,
    tally: Tally,
}

/// The number of layers that the share of argon is taken in: each holds
/// as many atoms as the others.
fn layers_of(flow: &Flow) -> usize {
    LAYERS.min(flow.particles / 100).max(1)
}

/// The time step of the collision fraction `zeta`.
fn time_step_of(zeta: f64) -> f64 {
    zeta / rates()[1]
}

fn one_run(flow: &Flow, turns: Turns, method: Method, zeta: f64, seed: u64) -> Result<Run, String> {
    let gas = maxwell_molecules();
    let masses = masses();
    let time_step = time_step_of(zeta);
    let per_particle = flow.length / flow.particles as f64;
    let mut planes: Planes<Kept> = Planes::new(
        flow.length,
        flow.cells,
        Ends::Walls(Wall::Specular, Wall::Specular),
        per_particle,
    )
    .with_density(DENSITY)
    .of_gases(&masses);
    // Argon in the first half and helium in the second, as many atoms of
    // the one as of the other: one pressure, at the temperature one.
    let mut start = stream(seed, &[3]);
    for particle in 0..flow.particles {
        let gas = if particle < flow.particles / 2 {
            ARGON
        } else {
            HELIUM
        };
        let position = 0.5 * flow.length * (gas as f64 + start.uniform());
        let spread = (1.0 / masses[gas]).sqrt();
        let velocity = [
            spread * start.normal(),
            spread * start.normal(),
            spread * start.normal(),
        ];
        planes.add_of_gas(gas, position, velocity);
    }

    let mut scheme = InCells::new(method, zeta);
    let mut rng = stream_of(seed, method, zeta, 3 + turns as u64);
    let layers = layers_of(flow);
    let mut in_order: Vec<(f64, u8)> = Vec::with_capacity(flow.particles);
    let mut looks = Vec::with_capacity(LOOKS + 1);
    let mut step = 0;
    for look in 0..=LOOKS {
        let at = (look as f64 / LOOKS as f64 * flow.time / time_step).round() as usize;
        let at = if look == 0 { 0 } else { at.max(step + 1) };
        while step < at {
            planes
                .advance(&mut scheme, &gas, time_step, turns.splitting(), &mut rng)
                .map_err(|refused: Refused| refused.to_string())?;
            step += 1;
        }
        // The atoms in the order of their places: the place of an atom
        // is counted in atoms from the first end.
        in_order.clear();
        in_order.extend(
            planes
                .positions()
                .iter()
                .copied()
                .zip(planes.gases().iter().copied()),
        );
        in_order.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        let all = in_order.len() as f64;
        let mut sums = [0.0; 2];
        let mut counts = [0.0_f64; 2];
        let mut level = 0.0;
        let along = ALONG_THE_TUBE.contains(&look);
        let mut in_layers = vec![[0.0_f64; 2]; if along { layers } else { 0 }];
        for (before, &(position, gas)) in in_order.iter().enumerate() {
            sums[gas as usize] += cos(PI * (before as f64 + 0.5) / all);
            counts[gas as usize] += 1.0;
            level += cos(PI * position / flow.length);
            if along {
                in_layers[before * layers / in_order.len()][gas as usize] += 1.0;
            }
        }
        looks.push(Look {
            time: step as f64 * time_step,
            mode: 0.5 * (sums[ARGON] / counts[ARGON] - sums[HELIUM] / counts[HELIUM]),
            level: level / all,
            share: in_layers
                .iter()
                .map(|of| of[ARGON] / (of[ARGON] + of[HELIUM]).max(1.0))
                .collect(),
        });
    }
    Ok(Run {
        looks,
        tally: planes.tally().clone(),
    })
}

/// The diffusion coefficient that a first mode decays with, over that of
/// the gas: from the slope of its logarithm after [`READ_FROM`] of the
/// run. `times` are in the units of the run, and `scale` is `D / L²`.
fn coefficient_of(times: &[f64], modes: &[f64], time: f64, scale: f64) -> f64 {
    let (mut read_at, mut logarithms) = (Vec::new(), Vec::new());
    for (&at, &mode) in times.iter().zip(modes) {
        if at >= READ_FROM * time && mode > 0.0 {
            read_at.push(at);
            logarithms.push(ln(mode));
        }
    }
    -slope(&read_at, &logarithms) / (PI * PI * scale)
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
    if flow.gas != Gas::MaxwellMolecules {
        return Err(
            "the gas of Test 13 is argon and helium as Maxwell molecules: no other can be asked for"
                .into(),
        );
    }
    let seeds = flow.seeds();
    let coefficient = diffusion_coefficient();
    // The time of the equation of diffusion, for a unit of that of a run.
    let scale = coefficient / (flow.length * flow.length);
    // The coefficient of a method at a step, over that of the gas, where
    // argon is the share `argon`.
    let by_the_step = |method: Method, zeta: f64, argon: f64| {
        coefficient_by_the_step(method, rate_of_the_drift_at(argon) * time_step_of(zeta))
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

    let layers = layers_of(&flow);
    let edges_of = |layer: usize| {
        (
            layer as f64 / layers as f64,
            (layer + 1) as f64 / layers as f64,
        )
    };

    // The run at a very short step: what the gas itself does, with the
    // little that the equation of diffusion leaves out. What a method is
    // to give along the run is set from it, moved by as much as the
    // equation moves with the coefficient of the step of the method.
    struct Reference {
        /// The first mode at each look, and the share of argon in each
        /// layer at each of the looks along the tube.
        modes: Vec<f64>,
        shares: Vec<Vec<f64>>,
        /// The equation of diffusion with the coefficient of its step.
        of_its_step: Vec<Diffused>,
    }
    let reference: Option<Reference> = cases.iter().zip(&made).find_map(|(case, runs)| {
        let runs = runs.as_ref().ok().filter(|_| case.at_a_very_short_step)?;
        let mean = |of: &dyn Fn(&Run) -> f64| runs.iter().map(of).sum::<f64>() / runs.len() as f64;
        let times: Vec<f64> = runs[0].looks.iter().map(|look| look.time * scale).collect();
        Some(Reference {
            modes: (0..=LOOKS)
                .map(|look| mean(&|run| run.looks[look].mode))
                .collect(),
            shares: ALONG_THE_TUBE
                .iter()
                .map(|&look| {
                    (0..layers)
                        .map(|layer| mean(&|run| run.looks[look].share[layer]))
                        .collect()
                })
                .collect(),
            of_its_step: diffusion(|argon| by_the_step(case.method, case.zeta, argon), &times),
        })
    });

    let mut curves = Vec::new();
    let mut refused = Vec::new();
    // For each method and splitting: the points of its diffusion
    // coefficient along the step, and what its steps counted.
    let mut along_the_step: Vec<(Method, Turns, Vec<Point>, Tally)> = Vec::new();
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
        let curve = |quantity: String, points: Vec<Point>| Curve {
            quantity,
            method: case.method,
            label: case.method.label(),
            collision_fraction: Some(case.zeta),
            longest_step: case.method.longest_step(),
            points,
            counted: counted.clone(),
        };
        let times: Vec<f64> = runs[0].looks.iter().map(|look| look.time).collect();
        // The equation of diffusion, with the coefficient of the gas and
        // with that of the method at its step.
        let of_the_equation: Vec<f64> = times.iter().map(|time| time * scale).collect();
        let of_the_gas = diffusion(|_| 1.0, &of_the_equation);
        let of_the_method = diffusion(
            |argon| by_the_step(case.method, case.zeta, argon),
            &of_the_equation,
        );

        // The first mode of the share of argon, and of the number density.
        let points = (0..=LOOKS)
            .map(|look| {
                let exact = 2.0 / PI * exp(-PI * PI * of_the_equation[look]);
                let modes: Vec<f64> = runs.iter().map(|run| run.looks[look].mode).collect();
                let off: Vec<f64> = modes.iter().map(|mode| mode - exact).collect();
                Point {
                    x: times[look],
                    quantity: None,
                    measured: Measured::of(&modes),
                    exact,
                    predicted: Some(match &reference {
                        Some(reference) if !case.at_a_very_short_step => {
                            reference.modes[look] * of_the_method[look].mode
                                / reference.of_its_step[look].mode
                        }
                        _ => of_the_method[look].mode,
                    }),
                    off: Measured::of(&off),
                    pairs_for_each_particle: None,
                }
            })
            .collect();
        curves.push(curve(format!("{MODE}, {how}"), points));
        let points = (0..=LOOKS)
            .map(|look| {
                let levels: Vec<f64> = runs.iter().map(|run| run.looks[look].level).collect();
                Point {
                    x: times[look],
                    quantity: None,
                    measured: Measured::of(&levels),
                    exact: 0.0,
                    predicted: None,
                    off: Measured::of(&levels),
                    pairs_for_each_particle: None,
                }
            })
            .collect();
        curves.push(curve(format!("{LEVEL}, {how}"), points));

        // The share of argon along the tube.
        for (which, &look) in ALONG_THE_TUBE.iter().enumerate() {
            let points = (0..layers)
                .map(|layer| {
                    let (from, to) = edges_of(layer);
                    let exact = of_the_gas[look].between(from, to);
                    let shares: Vec<f64> = runs
                        .iter()
                        .map(|run| run.looks[look].share[layer])
                        .collect();
                    let off: Vec<f64> = shares.iter().map(|share| share - exact).collect();
                    Point {
                        x: 0.5 * (from + to),
                        quantity: None,
                        measured: Measured::of(&shares),
                        exact,
                        predicted: Some(match &reference {
                            Some(reference) if !case.at_a_very_short_step => {
                                reference.shares[which][layer]
                                    + of_the_method[look].between(from, to)
                                    - reference.of_its_step[look].between(from, to)
                            }
                            _ => of_the_method[look].between(from, to),
                        }),
                        off: Measured::of(&off),
                        pairs_for_each_particle: None,
                    }
                })
                .collect();
            curves.push(curve(
                format!(
                    "{SHARE} at {} of the run, {how}",
                    ["a quarter", "a half", "the end"][which]
                ),
                points,
            ));
        }

        // The diffusion coefficient of each run.
        let measured: Vec<f64> = runs
            .iter()
            .map(|run| {
                let modes: Vec<f64> = run.looks.iter().map(|look| look.mode).collect();
                coefficient_of(&times, &modes, flow.time, scale)
            })
            .collect();
        let modes: Vec<f64> = of_the_method.iter().map(|at| at.mode).collect();
        let off: Vec<f64> = measured.iter().map(|ratio| ratio - 1.0).collect();
        let point = Point {
            x: case.zeta,
            quantity: None,
            measured: Measured::of(&measured),
            exact: 1.0,
            predicted: Some(coefficient_of(&times, &modes, flow.time, scale)),
            off: Measured::of(&off),
            pairs_for_each_particle: None,
        };
        if case.at_a_very_short_step {
            curves.push(Curve {
                quantity: format!("{COEFFICIENT}, {how}"),
                method: case.method,
                label: case.method.label(),
                collision_fraction: None,
                longest_step: case.method.longest_step(),
                points: vec![point],
                counted,
            });
        } else {
            match along_the_step
                .iter_mut()
                .find(|(method, turns, ..)| *method == case.method && *turns == case.turns)
            {
                Some((_, _, points, of_all)) => {
                    points.push(point);
                    of_all.add_tally(&tally);
                }
                None => along_the_step.push((case.method, case.turns, vec![point], tally)),
            }
        }
    }
    for (method, turns, points, tally) in along_the_step {
        curves.push(Curve {
            quantity: format!("{COEFFICIENT}, {}", turns.name()),
            method,
            label: method.label(),
            collision_fraction: None,
            longest_step: method.longest_step(),
            points,
            counted: Counted::from(&tally),
        });
    }
    if curves.is_empty() {
        return Err(match refused.first() {
            Some((_, _, why)) => format!("every run was refused: {why}"),
            None => "no method takes a step that is asked for".to_string(),
        });
    }

    // The lines: the answer of the equation of diffusion, and what each
    // method is to give along the step.
    let times = evenly(0.0, flow.time, 121);
    let mut lines = vec![Line {
        name: "the equation of diffusion".to_string(),
        quantity: Some(MODE.to_string()),
        method: None,
        collision_fraction: None,
        y: times
            .iter()
            .map(|&time| 2.0 / PI * exp(-PI * PI * scale * time))
            .collect(),
        x: times,
    }];
    let looked_at: Vec<f64> = ALONG_THE_TUBE
        .iter()
        .map(|&look| look as f64 / LOOKS as f64 * flow.time * scale)
        .collect();
    for (at, name) in diffusion(|_| 1.0, &looked_at)
        .iter()
        .zip(["a quarter", "a half", "the end"])
    {
        lines.push(Line {
            name: format!("the equation of diffusion at {name} of the run"),
            quantity: Some(SHARE.to_string()),
            method: None,
            collision_fraction: None,
            x: (0..PLACES)
                .map(|place| (place as f64 + 0.5) / PLACES as f64)
                .collect(),
            y: at.share.clone(),
        });
    }
    for &method in &flow.methods {
        let reach = method.longest_step().unwrap_or(1.0);
        let steps: Vec<f64> = evenly(0.0, 1.0, 21)
            .into_iter()
            .filter(|&zeta| zeta > 0.0 && zeta <= reach)
            .collect();
        let looks: Vec<f64> = (0..=LOOKS)
            .map(|look| look as f64 / LOOKS as f64 * flow.time)
            .collect();
        let of_the_equation: Vec<f64> = looks.iter().map(|time| time * scale).collect();
        lines.push(Line {
            name: "the diffusion coefficient that the method is to give, over that of the gas"
                .to_string(),
            quantity: Some(COEFFICIENT.to_string()),
            method: Some(method),
            collision_fraction: None,
            y: steps
                .iter()
                .map(|&zeta| {
                    let modes: Vec<f64> =
                        diffusion(|argon| by_the_step(method, zeta, argon), &of_the_equation)
                            .iter()
                            .map(|at| at.mode)
                            .collect();
                    coefficient_of(&looks, &modes, flow.time, scale)
                })
                .collect(),
            x: steps,
        });
    }

    let [alike_argon, unlike, alike_helium] = rates();
    let masses = masses();
    let mut notes = vec![
        format!(
            "Argon and helium are the Maxwell molecules of Test 7: the masses {:.4} and {:.4}, \
             the collision rates {alike_argon:.4}, {unlike:.4} and {alike_helium:.4} of two \
             atoms of argon, of one of each and of two of helium, and the diffusion coefficient \
             {coefficient:.4}, at unit temperature and number density.",
            masses[0], masses[1],
        ),
        format!(
            "A step of the collision fraction ζ is ζ / {unlike:.4} long: an atom of one gas \
             among the other meets others at the rate {unlike:.4}, the largest of the tube."
        ),
        format!(
            "The tube is {:.0} long and the run {:.0}: by the equation of diffusion the first \
             mode falls to {:.3} of what it was at the start. The diffusion coefficient of a \
             run is read from the first mode after {READ_FROM} of the run.",
            flow.length,
            flow.time,
            exp(-PI * PI * scale * flow.time),
        ),
        format!(
            "The drift between the gases decays at the rate {:.4} in argon and {:.4} in helium, \
             so the error of a step is ten times larger at the end of the argon, and what a \
             method is to give is the equation of diffusion with a coefficient that depends on \
             the share of argon.",
            rate_of_the_drift_at(1.0),
            rate_of_the_drift_at(0.0),
        ),
        if reference.is_some() {
            "Along the run, what a method is to give is set from the run at a very short step: \
             what that run measured, moved by as much as the equation of diffusion moves with \
             the coefficient of the step of the method. The two gases take some mean collision \
             times to begin to diffuse as the equation has them, and are behind it by as much \
             for the rest of the run, whatever the method. For the diffusion coefficient, \
             which is read from the rate of the decay, it is the equation itself."
                .to_string()
        } else {
            "What a method is to give is the equation of diffusion with the coefficient of its \
             step: there is no run at a very short step to set it from."
                .to_string()
        },
        "The gas swings from end to end of the tube as a sound wave for the whole of the run: \
         the helium goes into the argon before the argon goes into it. The first mode of the \
         number density shows it."
            .to_string(),
        format!(
            "A place along the tube is counted in atoms: the share of all the atoms that are \
             before it. The share of argon is taken in {layers} layers of as many atoms each, \
             and so are both answers."
        ),
    ];
    notes.extend(notes_on_what_is_left_out(&flow.left_out(), &refused));

    let mut result = TestResult {
        test: 13,
        title: TITLE.to_string(),
        gas: GAS.to_string(),
        version: env!("CARGO_PKG_VERSION").to_string(),
        x: "the time for the first modes, the share of the atoms before a place for the share \
            of argon, and the collision fraction for the diffusion coefficient"
            .to_string(),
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
            ("short_step".to_string(), flow.short_step),
            ("mass_of_argon".to_string(), masses[0]),
            ("mass_of_helium".to_string(), masses[1]),
            ("rate_of_two_of_argon".to_string(), alike_argon),
            ("rate_of_one_of_each".to_string(), unlike),
            ("rate_of_two_of_helium".to_string(), alike_helium),
            ("diffusion_coefficient".to_string(), coefficient),
            (
                "time_of_the_first_mode".to_string(),
                1.0 / (PI * PI * scale),
            ),
            (
                "time_step_of_unit_collision_fraction".to_string(),
                time_step_of(1.0),
            ),
            ("read_from".to_string(), READ_FROM),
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

    #[test]
    fn the_equation_of_diffusion_is_solved_as_its_series_says() {
        let times = [0.01, 0.05, 0.15];
        let solved = diffusion(|_| 1.0, &times);
        for (at, &time) in solved.iter().zip(&times) {
            assert!(
                (at.mode - 2.0 / PI * exp(-PI * PI * time)).abs() < 2e-4,
                "{} at {time}",
                at.mode
            );
            // The share at a quarter of the tube, from the series.
            let series = |place: f64| {
                0.5 + (1..200)
                    .step_by(2)
                    .map(|k| {
                        let k = k as f64;
                        2.0 / (k * PI)
                            * sin(0.5 * k * PI)
                            * cos(k * PI * place)
                            * exp(-k * k * PI * PI * time)
                    })
                    .sum::<f64>()
            };
            let place = 50;
            let middle = (place as f64 + 0.5) / PLACES as f64;
            assert!(
                (at.share[place] - series(middle)).abs() < 5e-4,
                "{} against {} at {time}",
                at.share[place],
                series(middle)
            );
            // Nothing is lost through the ends.
            let all = at.share.iter().sum::<f64>() / PLACES as f64;
            assert!((all - 0.5).abs() < 1e-12);
            assert!((at.between(0.0, 1.0) - 0.5).abs() < 1e-12);
        }
        // A coefficient that is larger gives the same shares sooner.
        let sooner = diffusion(|_| 2.0, &[0.025]);
        assert!((sooner[0].mode - solved[1].mode).abs() < 2e-4);
        // And one that is smaller in the argon holds the argon back: the
        // mode decays more slowly than with the larger of the two, and
        // faster than with the smaller.
        let between = diffusion(|argon| 1.0 - 0.3 * argon, &[0.05])[0].mode;
        assert!(between > solved[1].mode);
        assert!(between < diffusion(|_| 0.7, &[0.05])[0].mode);
    }
}
