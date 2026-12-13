//! Test 5: viscosity, a gas sheared between two walls.
//!
//! Two runs measure the viscosity that a method gives the gas at a step.
//!
//! **The sheared gas.** A gas between two flat walls many mean free paths
//! apart, at the temperature of the gas, that slide along themselves in
//! opposite directions. Once the flow is steady, the same momentum crosses
//! every plane between the walls in a unit of time: the shear stress. The
//! viscosity is that stress over the rate of shear in the middle half of
//! the gap, away from the layers at the walls in which the gas slips.
//!
//! **The shear wave.** A gas with no walls, whose velocity along y is a
//! sine wave along x at the start, left to die away. The viscosity is the
//! rate at which the wave dies, over the square of its wave number.
//!
//! Against: the viscosity of the gas from the theory of Chapman and
//! Enskog, and the same run at a step so short that the method no longer
//! matters, made with Bird's scheme.
//!
//! # How the viscosity is taken from a run
//!
//! The stress is counted where it is exact: every particle that crosses a
//! face between two cells carries its momentum over, and the count of a
//! whole run, over the time of the run, is the stress with nothing left to
//! the moment at which the gas is looked at.
//!
//! The viscosity rises with the temperature, as `T^ω`, and the gas is a
//! little warmer in the middle of the gap, where the shear heats it. So
//! the velocity is fitted with a straight line not against `x` but against
//! `∫ dx / T^ω`, along which it is straight if the stress is even, and the
//! viscosity that comes out is that at the temperature one. The shear
//! wave warms the gas as it dies, and is fitted against `∫ T^ω dt` for
//! the same reason.
//!
//! # What a method is to give
//!
//! [`crate::flow::coefficient_by_the_step`]: the viscosity of the gas, times
//! `(x/2)(1 + r)/(1 - r)`, with `x` the time step in relaxation times of
//! the shear stress and `r` what one collision step of the method leaves
//! of a stress, Eq. (34). For Maxwell molecules the stress relaxes at half
//! the collision rate, `x = ζ/2`, and this is exact as far as the stress
//! is made and relaxed evenly; for hard spheres the stress is not one
//! mode of the gas, and it is a guide.
//!
//! The time relaxed method, which Test 17 puts through this test, leaves
//! of a stress what its own scheme says
//! ([`crate::method::Method::leaves_at`]) and, in cells of few
//! particles, what the particles that it replaces keep
//! ([`crate::flow::viscosity_in_cells`]).

use std::collections::BTreeMap;
use std::f64::consts::PI;

use hdsmc::Tally;
use hdsmc::math::{ln, pow};
use hdsmc::planes::{DiffuseWall, Ends, Planes, Refused, Wall};

use crate::flow::{
    DENSITY, Gas, MEAN_FREE_PATH, ROOM_FOR_THE_DENSEST_CELL, Turns, coefficient_at,
    notes_on_what_is_left_out, runs_of_every_case, slope, viscosity_in_cells,
};
use crate::method::{InCells, Kept, Method};
use crate::request::{
    Flow, Request, methods_of_every_comparison, steps_of_every_comparison, stream, stream_of,
};
use crate::result::{Counted, Curve, Line, Measured, Point, TestResult, evenly};

pub const TITLE: &str = "Viscosity: a gas sheared between two walls";
pub const GAS: &str = "Maxwell molecules, hard spheres";

pub(crate) const OF_THE_SHEARED_GAS: &str = "the viscosity, over that of the theory";
const OF_THE_WAVE: &str =
    "the viscosity by the rate at which a shear wave dies, over that of the theory";

/// How much hotter than its walls the gas of a flow can get: the bound of
/// hard spheres is set for a gas this hot.
pub(crate) const HEATED: f64 = 1.1;

/// The relaxation times of the stress that a shear wave is left for before
/// its dying is measured: the gas starts with the velocity of the wave and
/// no stress, and the stress has to grow first.
const BEFORE_THE_WAVE_IS_MEASURED: f64 = 10.0;

/// What the test runs with, unless the request says otherwise: sized for
/// the runs that the article shows, which take minutes on a laptop.
pub fn settings() -> Flow {
    Flow {
        particles: 100_000,
        runs: 8,
        seed: 1,
        collision_fractions: steps_of_every_comparison(),
        methods: methods_of_every_comparison(),
        time: 4_000.0,
        settle: 600.0,
        cells: 200,
        length: 40.0,
        gas: Gas::MaxwellMolecules,
        wall_speed: 0.6,
        wall_temperatures: [1.0, 1.0],
        turns: vec![Turns::InTurn],
        short_step: 0.05,
        beam_share: 0.1,
        beam_speed: 4.0,
        wave_runs: 64,
        wave_length: 100.0,
        radii: [1.0, 2.0],
        wall_speeds: vec![1.0],
        height: 1.0,
        layers: 1,
    }
}

fn refused(refused: Refused) -> String {
    refused.to_string()
}

/// How much less viscous Maxwell molecules are when they are sheared at
/// the rate `a`, in relaxation times of the stress: the viscosity is
/// `1 - 3.111 a²` of that of a slow shear, to the first term that the
/// rate brings (Tij and Santos, Phys. Fluids 7, 2858, 1995, for the gas
/// between two sliding walls).
pub const THINNED_BY_THE_SHEAR: f64 = 3.111;

/// What one run of the sheared gas measured.
pub(crate) struct Sheared {
    /// The viscosity at unit temperature.
    pub viscosity: f64,
    /// How far behind a wall the gas would have the speed of the wall, if
    /// its velocity went on in a straight line: the slip.
    pub slip: f64,
    /// The same with the rate of shear that the stress and the viscosity
    /// of the theory give, which scatters less than the measured one.
    pub slip_by_the_stress: f64,
    /// The rate of shear in the middle of the gap.
    pub rate_of_shear: f64,
    /// The velocity along the walls and the temperature of each cell.
    pub velocity: Vec<f64>,
    pub temperature: Vec<f64>,
    pub tally: Tally,
}

/// One run of the sheared gas. The bound of hard spheres is set for a gas
/// at the temperature `hottest`.
pub(crate) fn sheared(
    flow: &Flow,
    hottest: f64,
    method: Method,
    zeta: f64,
    seed: u64,
) -> Result<Sheared, String> {
    let gas = flow.gas.model(hottest);
    let time_step = gas.time_step(zeta);
    let half = 0.5 * flow.wall_speed;
    let ends = Ends::Walls(
        Wall::Diffuse(DiffuseWall::sliding(flow.wall_temperatures[0], -half)),
        Wall::Diffuse(DiffuseWall::sliding(flow.wall_temperatures[1], half)),
    );
    let per_particle = flow.length / flow.particles as f64;
    let mut planes: Planes<Kept> =
        Planes::new(flow.length, flow.cells, ends, per_particle).with_density(DENSITY);
    let (length, speed) = (flow.length, flow.wall_speed);
    planes.fill(
        flow.particles,
        |x| ([0.0, speed * (x / length - 0.5), 0.0], 1.0),
        &mut stream(seed, &[0]),
    );

    let mut scheme = InCells::new(method, zeta);
    let mut rng = stream_of(seed, method, zeta, 0);
    let splitting = flow.turns[0].splitting();
    for _ in 0..(flow.settle / time_step).ceil() as usize {
        planes
            .advance(&mut scheme, &gas, time_step, splitting, &mut rng)
            .map_err(refused)?;
    }
    planes.clear_counts();
    let mut profile = planes.profile();
    let steps = ((flow.time / time_step).round() as usize).max(1);
    // The gas is looked at twice in a mean collision time.
    let every = ((0.5 / time_step).round() as usize).max(1);
    for step in 0..steps {
        planes
            .advance(&mut scheme, &gas, time_step, splitting, &mut rng)
            .map_err(refused)?;
        if step % every == 0 {
            planes.sample(&mut profile);
        }
    }
    let elapsed = steps as f64 * time_step;

    // The momentum along the walls that crossed a face towards larger x:
    // the same at every face of a steady flow, so the mean of all of them.
    let faces = 1..flow.cells;
    let stress = faces
        .clone()
        .map(|face| planes.crossed(face).momentum[1])
        .sum::<f64>()
        / faces.len() as f64
        * per_particle
        / elapsed;

    let width = planes.width();
    let exponent = flow.gas.exponent();
    let velocity: Vec<f64> = (0..flow.cells)
        .map(|cell| profile.velocity(cell)[1])
        .collect();
    let temperature: Vec<f64> = (0..flow.cells)
        .map(|cell| profile.temperature(cell))
        .collect();
    // `∫ dx / T^ω` to the middle of each cell.
    let mut along = Vec::with_capacity(flow.cells);
    let mut so_far = 0.0;
    for &temperature in &temperature {
        let across = width / pow(temperature, exponent);
        along.push(so_far + 0.5 * across);
        so_far += across;
    }
    let middle = flow.cells / 4..flow.cells - flow.cells / 4;
    let against_the_warmth = slope(&along[middle.clone()], &velocity[middle.clone()]);
    let viscosity = -stress / against_the_warmth;

    let places: Vec<f64> = middle.clone().map(|cell| planes.middle_of(cell)).collect();
    let rate_of_shear = slope(&places, &velocity[middle]);
    Ok(Sheared {
        viscosity,
        // Where the velocity of the middle half meets that of the walls,
        // if it goes on in a straight line through a gas that is as warm
        // as the walls all the way: the gap is `so_far` wide in `∫ dx / T^ω`.
        slip: 0.5 * (flow.wall_speed / against_the_warmth - so_far),
        slip_by_the_stress: 0.5 * (flow.wall_speed * flow.gas.viscosity() / -stress - so_far),
        rate_of_shear,
        velocity,
        temperature,
        tally: planes.tally().clone(),
    })
}

/// The rate at which a shear wave of the wave number `k` dies, over
/// `μ k² / ρ`, the rate of a wave so long that the gas has only its
/// viscosity: the correction for the length of the wave.
///
/// With unit number density and temperature, and `τ_s` and `τ_q` the times
/// in which the stress and the heat flux relax, the rate `-λ` is the root
/// next to `τ_s k²` of
///
/// ```text
/// λ + 1/τ_s + (2/5) k² / (λ + 1/τ_q) + (16/15) τ_s k² + k² / λ = 0.
/// ```
///
/// These are the equations of the velocity, the stress and the heat flux
/// of a shear wave, with the next moment of the velocities after them
/// taken from the gradient of the stress (the regularised thirteen moment
/// equations). The thirteen moments alone, without the term of 16/15,
/// have the wave die faster than a long one, which is wrong: it dies
/// slower. To the first power of `k²` the rate is
///
/// ```text
/// 1 - (τ_s² / 15 + (2/5) τ_s τ_q) k²,
/// ```
///
/// which for Maxwell molecules, `τ_q = (3/2) τ_s`, is `1 - (2/3) τ_s² k²`:
/// the first term that the expansion of Chapman and Enskog has beyond the
/// viscosity (the super-Burnett term), and exact for them. For hard
/// spheres the 16/15 and the 2/5 are not exactly these, and the
/// correction is a good guide and no more.
pub(crate) fn rate_of_a_wave_over_that_of_a_long_one(k: f64, stress: f64, heat: f64) -> f64 {
    let k2 = k * k;
    let held = 1.0 / stress + 16.0 / 15.0 * stress * k2;
    let of = |rate: f64| rate + held + 0.4 * k2 / (rate + 1.0 / heat) + k2 / rate;
    let slope_of = |rate: f64| {
        1.0 - 0.4 * k2 / ((rate + 1.0 / heat) * (rate + 1.0 / heat)) - k2 / (rate * rate)
    };
    let mut rate = -stress * k2;
    for _ in 0..50 {
        rate -= of(rate) / slope_of(rate);
    }
    -rate / (stress * k2)
}

/// The same for the times in which the stress and the heat flux of a gas
/// relax.
fn rate_of_a_wave_of(k: f64, gas: Gas) -> f64 {
    rate_of_a_wave_over_that_of_a_long_one(k, gas.time_of_the_stress(), gas.time_of_the_heat_flux())
}

/// What one run of the shear wave measured.
struct Wave {
    viscosity: f64,
    tally: Tally,
}

fn wave(flow: &Flow, method: Method, zeta: f64, seed: u64) -> Result<Wave, String> {
    let gas = flow.gas.model(HEATED);
    let time_step = gas.time_step(zeta);
    let width = flow.length / flow.cells as f64;
    let cells = ((flow.wave_length / width).round() as usize).max(2);
    let particles = ((flow.particles_of_a_cell() * cells as f64).round() as usize).max(100);
    let k = 2.0 * PI / flow.wave_length;
    let speed = flow.wall_speed;

    let mut planes: Planes<Kept> = Planes::new(
        flow.wave_length,
        cells,
        Ends::Periodic,
        flow.wave_length / particles as f64,
    )
    .with_density(DENSITY);
    planes.fill(
        particles,
        |x| ([0.0, speed * libm::sin(k * x), 0.0], 1.0),
        &mut stream(seed, &[1]),
    );
    // The height of the wave: twice the mean of v_y sin(kx).
    let height = |planes: &Planes<Kept>| -> f64 {
        let sum: f64 = planes
            .positions()
            .iter()
            .zip(planes.velocities())
            .map(|(&x, velocity)| velocity[1] * libm::sin(k * x))
            .sum();
        2.0 * sum / particles as f64
    };

    let stress = flow.gas.time_of_the_stress();
    let from = BEFORE_THE_WAVE_IS_MEASURED * stress;
    // A long wave falls to 1/e in the time ρ / μ k².
    let to = from + 1.0 / (flow.gas.viscosity() * k2(k));
    let steps = (to / time_step).ceil() as usize;
    // The wave is looked at once in a mean collision time.
    let every = ((1.0 / time_step).round() as usize).max(1);
    let exponent = flow.gas.exponent();

    let mut scheme = InCells::new(method, zeta);
    let mut rng = stream_of(seed, method, zeta, 1);
    let splitting = flow.turns[0].splitting();
    let at_the_start = height(&planes);
    // The energy of the gas is kept, so what the wave loses warms it: the
    // temperature is one at the start, and rises by a sixth of the fall of
    // the square of the height.
    let warmth = |height: f64| {
        pow(
            1.0 + (at_the_start * at_the_start - height * height) / 6.0,
            exponent,
        )
    };
    let (mut warmed, mut before) = (0.0, warmth(at_the_start));
    let (mut along, mut logs) = (Vec::new(), Vec::new());
    for step in 1..=steps {
        planes
            .advance(&mut scheme, &gas, time_step, splitting, &mut rng)
            .map_err(refused)?;
        if step % every == 0 {
            let height = height(&planes);
            if height <= 0.0 {
                return Err(
                    "the shear wave died into its noise: it needs more particles".to_string(),
                );
            }
            // `∫ T^ω dt` so far, by the trapezoid rule.
            let now = warmth(height);
            warmed += 0.5 * (before + now) * every as f64 * time_step;
            before = now;
            if step as f64 * time_step >= from {
                along.push(warmed);
                logs.push(ln(height));
            }
        }
    }
    if along.len() < 3 {
        return Err(
            "the shear wave is looked at fewer than three times: its step is too long".to_string(),
        );
    }
    let rate = -slope(&along, &logs);
    Ok(Wave {
        viscosity: rate / (k2(k) * rate_of_a_wave_of(k, flow.gas)),
        tally: planes.tally().clone(),
    })
}

fn k2(k: f64) -> f64 {
    k * k
}

/// A point of a curve along the collision fraction: a coefficient over
/// that of the theory, run by run.
pub(crate) fn point(zeta: f64, over_the_theory: &[f64], predicted: Option<f64>) -> Point {
    let off: Vec<f64> = over_the_theory.iter().map(|ratio| ratio - 1.0).collect();
    Point {
        x: zeta,
        quantity: None,
        measured: Measured::of(over_the_theory),
        exact: 1.0,
        predicted,
        off: Measured::of(&off),
        pairs_for_each_particle: None,
    }
}

/// The curves of one quantity: one for each method, along the collision
/// fraction, and one of a single point for the run at a very short step.
/// `measured` has, for each case that was run, its ratios to the theory
/// run by run and what its collision steps counted.
pub(crate) fn curves_along_the_step(
    quantity: &str,
    cases: &[Case],
    measured: &[Option<(Vec<f64>, Tally)>],
    predicted: impl Fn(Method, f64) -> f64,
) -> Vec<Curve> {
    let mut curves: Vec<(Curve, Tally)> = Vec::new();
    for (case, measured) in cases.iter().zip(measured) {
        let Some((ratios, tally)) = measured else {
            continue;
        };
        let point = point(case.zeta, ratios, Some(predicted(case.method, case.zeta)));
        let name = if case.at_a_very_short_step {
            format!("{quantity}, at a very short step")
        } else {
            quantity.to_string()
        };
        let known = curves
            .iter_mut()
            .find(|(curve, _)| curve.method == case.method && curve.quantity == name);
        match known {
            Some((curve, all)) => {
                curve.points.push(point);
                all.add_tally(tally);
            }
            None => curves.push((
                Curve {
                    quantity: name,
                    method: case.method,
                    label: case.method.label(),
                    collision_fraction: case.at_a_very_short_step.then_some(case.zeta),
                    longest_step: case.method.longest_step(),
                    points: vec![point],
                    counted: Counted::from(tally),
                },
                tally.clone(),
            )),
        }
    }
    curves
        .into_iter()
        .map(|(mut curve, tally)| {
            curve.counted = Counted::from(&tally);
            curve
        })
        .collect()
}

/// A method at a step, and whether it is the run at a very short step.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Case {
    pub method: Method,
    pub zeta: f64,
    pub at_a_very_short_step: bool,
}

/// The cases of a test that measures a coefficient: every method at every
/// step that it has room for, and Bird's scheme at the very short step.
pub(crate) fn cases_of(flow: &Flow) -> Vec<Case> {
    let mut cases: Vec<Case> = flow
        .cases()
        .into_iter()
        .map(|(method, zeta)| Case {
            method,
            zeta,
            at_a_very_short_step: false,
        })
        .collect();
    if flow.short_step > 0.0 {
        cases.push(Case {
            method: Method::Bird,
            zeta: flow.short_step,
            at_a_very_short_step: true,
        });
    }
    cases
}

/// The lines of what each method is to give, along the collision fraction.
pub(crate) fn lines_of_the_methods(
    flow: &Flow,
    quantity: &str,
    predicted: impl Fn(Method, f64) -> f64,
) -> Vec<Line> {
    let longest_asked = flow
        .collision_fractions
        .iter()
        .fold(0.0_f64, |longest, &zeta| longest.max(zeta));
    flow.methods
        .iter()
        .map(|&method| {
            let to = method.longest_step().map_or(longest_asked, |longest| {
                longest_asked.min(longest / ROOM_FOR_THE_DENSEST_CELL)
            });
            let zetas = evenly(0.0, to, 51)[1..].to_vec();
            Line {
                name: format!("what {} is to give", method.label()),
                quantity: Some(quantity.to_string()),
                method: Some(method),
                collision_fraction: None,
                y: zetas.iter().map(|&zeta| predicted(method, zeta)).collect(),
                x: zetas,
            }
        })
        .collect()
}

pub fn run(request: &Request) -> Result<TestResult, String> {
    run_with(request, settings())
}

/// The test with other settings where the request leaves them out: a
/// test beyond the article makes the same runs with other methods and at
/// other steps (Tests 16 and 17).
pub(crate) fn run_with(request: &Request, given: Flow) -> Result<TestResult, String> {
    let flow = request.flow(given)?;
    let cases = cases_of(&flow);
    let seeds = flow.seeds();
    let gas = flow.gas;
    let theory = gas.viscosity();
    let hottest = HEATED * flow.wall_temperatures[0].max(flow.wall_temperatures[1]);
    let step_of_unit_fraction = gas.model(hottest).time_step(1.0);
    let particles_of_a_cell = flow.particles_of_a_cell();
    let predicted = |method: Method, zeta: f64| {
        viscosity_in_cells(
            method,
            zeta * step_of_unit_fraction / gas.time_of_the_stress(),
            zeta,
            particles_of_a_cell,
        )
    };
    let mut left_out = Vec::new();

    // The sheared gas.
    let made = runs_of_every_case(cases.len(), &seeds, |case, seed| {
        sheared(&flow, hottest, cases[case].method, cases[case].zeta, seed)
    });
    let mut shown: Option<&Vec<Sheared>> = None;
    let of_the_sheared_gas: Vec<Option<(Vec<f64>, Tally)>> = cases
        .iter()
        .zip(&made)
        .map(|(case, runs)| match runs {
            Ok(runs) => {
                if case.at_a_very_short_step || shown.is_none() {
                    shown = Some(runs);
                }
                let mut tally = Tally::new();
                runs.iter().for_each(|run| tally.add_tally(&run.tally));
                Some((
                    runs.iter().map(|run| run.viscosity / theory).collect(),
                    tally,
                ))
            }
            Err(why) => {
                left_out.push((case.method, case.zeta, why.clone()));
                None
            }
        })
        .collect();
    let Some(shown) = shown else {
        return Err(match left_out.first() {
            Some((_, _, why)) => format!("every run was refused: {why}"),
            None => "no method takes a step that is asked for".to_string(),
        });
    };
    let mut curves =
        curves_along_the_step(OF_THE_SHEARED_GAS, &cases, &of_the_sheared_gas, predicted);

    // The shear wave.
    let wave_seeds: Vec<u64> = (0..flow.wave_runs as u64)
        .map(|run| flow.seed + run)
        .collect();
    let k = 2.0 * PI / flow.wave_length;
    if !wave_seeds.is_empty() {
        let made = runs_of_every_case(cases.len(), &wave_seeds, |case, seed| {
            wave(&flow, cases[case].method, cases[case].zeta, seed)
        });
        let of_the_wave: Vec<Option<(Vec<f64>, Tally)>> = cases
            .iter()
            .zip(&made)
            .map(|(case, runs)| match runs {
                Ok(runs) => {
                    let mut tally = Tally::new();
                    runs.iter().for_each(|run| tally.add_tally(&run.tally));
                    Some((
                        runs.iter().map(|run| run.viscosity / theory).collect(),
                        tally,
                    ))
                }
                Err(why) => {
                    left_out.push((case.method, case.zeta, format!("the shear wave: {why}")));
                    None
                }
            })
            .collect();
        // What a method is to give for the wave: the viscosity of its
        // step, and the correction for the length of the wave with the
        // times in which its stress and its heat flux relax at that step,
        // over the correction that was taken out, which is that of the
        // gas itself.
        let predicted_of_the_wave = |method: Method, zeta: f64| {
            let step = zeta * step_of_unit_fraction;
            let (stress, heat) = (gas.time_of_the_stress(), gas.time_of_the_heat_flux());
            // What the particles replaced keep is counted for the stress
            // and not for the heat flux, which is in the correction alone.
            let of_the_stress =
                viscosity_in_cells(method, step / stress, zeta, particles_of_a_cell);
            let of_the_heat = coefficient_at(method, step / heat, zeta);
            of_the_stress
                * rate_of_a_wave_over_that_of_a_long_one(
                    k,
                    stress * of_the_stress,
                    heat * of_the_heat,
                )
                / rate_of_a_wave_of(k, gas)
        };
        curves.extend(curves_along_the_step(
            OF_THE_WAVE,
            &cases,
            &of_the_wave,
            predicted_of_the_wave,
        ));
    }

    // The flow that is shown: that of the very short step, if there is one.
    let mean_of =
        |of: &dyn Fn(&Sheared) -> f64| shown.iter().map(of).sum::<f64>() / shown.len() as f64;
    let across: Vec<f64> = (0..flow.cells)
        .map(|cell| (cell as f64 + 0.5) / flow.cells as f64)
        .collect();
    let error_of = |of: &dyn Fn(&Sheared) -> f64| {
        let mean = mean_of(of);
        let squares: f64 = shown
            .iter()
            .map(|run| (of(run) - mean) * (of(run) - mean))
            .sum();
        (squares / (shown.len() * (shown.len() - 1).max(1)) as f64).sqrt()
    };
    let rate_of_shear = mean_of(&|run| run.rate_of_shear);
    let slip = mean_of(&|run| run.slip);
    let warmest = (0..flow.cells)
        .map(|cell| mean_of(&|run| run.temperature[cell]))
        .fold(0.0_f64, f64::max);
    let width = flow.length / flow.cells as f64;

    let mut lines = lines_of_the_methods(&flow, OF_THE_SHEARED_GAS, predicted);
    lines.push(Line {
        name: "the velocity of the gas along the walls, over the speed of one wall past the other"
            .to_string(),
        quantity: Some("velocity across the gap".to_string()),
        method: None,
        collision_fraction: None,
        y: (0..flow.cells)
            .map(|cell| mean_of(&|run| run.velocity[cell]) / flow.wall_speed)
            .collect(),
        x: across.clone(),
    });
    lines.push(Line {
        name: "the temperature of the gas".to_string(),
        quantity: Some("temperature across the gap".to_string()),
        method: None,
        collision_fraction: None,
        y: (0..flow.cells)
            .map(|cell| mean_of(&|run| run.temperature[cell]))
            .collect(),
        x: across,
    });

    let mut notes = vec![
        format!(
            "The gas is {}. The viscosity of the theory is {theory:.6} at unit temperature, and \
             a step of the collision fraction ζ is {step_of_unit_fraction:.4} ζ mean collision \
             times long.",
            gas.name()
        ),
        format!(
            "The stress is counted at the faces between the cells, over the whole run. The rate \
             of shear is that of the middle half of the gap, {:.4} in a mean collision time, \
             which is {:.3} in a relaxation time of the stress; the gas there is up to {:.1}% \
             warmer than the walls, which is taken out.",
            rate_of_shear,
            rate_of_shear * gas.time_of_the_stress(),
            100.0 * (warmest - 1.0),
        ),
        format!(
            "A cell is {:.3} mean free paths wide. Cells of that width raise the viscosity of a \
             particle method by some {:.2}%, whatever the collision step (Alexander, Garcia and \
             Alder 1998, for hard spheres): the same in every run of this test.",
            width / MEAN_FREE_PATH,
            100.0 * 16.0 / (45.0 * PI) * (width / MEAN_FREE_PATH) * (width / MEAN_FREE_PATH),
        ),
        format!(
            "A gas sheared this fast is a little less viscous than one sheared slowly: by              {THINNED_BY_THE_SHEAR} times the square of the rate of shear in relaxation times of              the stress for Maxwell molecules (Tij and Santos 1995), which is {:.2}% here, and by              about as much for hard spheres. Like the width of the cells it is the same in every              run of this test, and the run at a very short step has both.",
            100.0 * THINNED_BY_THE_SHEAR * (rate_of_shear * gas.time_of_the_stress()).powi(2),
        ),
    ];
    if !wave_seeds.is_empty() {
        notes.push(format!(
            "The shear wave is {} long, {:.0} mean free paths. A wave of that length dies slower \
             than a long one, and its rate is set against that of a long wave times {:.5}: the \
             first term beyond the viscosity, which is exact for Maxwell molecules and a guide \
             for hard spheres. What a method is to give has that term for the gas of its step.",
            flow.wave_length,
            flow.wave_length / MEAN_FREE_PATH,
            rate_of_a_wave_of(k, gas),
        ));
    }
    notes.extend(notes_on_what_is_left_out(&flow.left_out(), &left_out));

    let mut result = TestResult {
        test: 5,
        title: TITLE.to_string(),
        gas: gas.name().to_string(),
        version: env!("CARGO_PKG_VERSION").to_string(),
        x: "the collision fraction of a step".to_string(),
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
            ("settle".to_string(), flow.settle),
            ("wall_speed".to_string(), flow.wall_speed),
            ("short_step".to_string(), flow.short_step),
            ("wave_runs".to_string(), flow.wave_runs as f64),
            ("wave_length".to_string(), flow.wave_length),
            ("mean_free_path".to_string(), MEAN_FREE_PATH),
            ("viscosity_of_the_theory".to_string(), theory),
            ("time_of_the_stress".to_string(), gas.time_of_the_stress()),
            (
                "time_step_of_unit_collision_fraction".to_string(),
                step_of_unit_fraction,
            ),
            ("rate_of_shear".to_string(), rate_of_shear),
            ("slip".to_string(), slip),
            ("error_of_the_slip".to_string(), error_of(&|run| run.slip)),
            (
                "slip_by_the_stress".to_string(),
                mean_of(&|run| run.slip_by_the_stress),
            ),
            (
                "error_of_the_slip_by_the_stress".to_string(),
                error_of(&|run| run.slip_by_the_stress),
            ),
            (
                "strang".to_string(),
                f64::from(flow.turns[0] == Turns::Strang),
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

    #[test]
    fn a_short_wave_dies_slower_than_its_viscosity_alone_says() {
        // To the first power of k²: 1 - (τ_s²/15 + 0.4 τ_s τ_q) k², which
        // is 1 - (2/3) τ_s² k² = 1 - (8/3) k² for Maxwell molecules.
        let k = 2.0 * PI / 200.0;
        let ratio = rate_of_a_wave_of(k, Gas::MaxwellMolecules);
        assert!((ratio - (1.0 - 8.0 / 3.0 * k * k)).abs() < 3e-5, "{ratio}");
        assert!(ratio < 1.0);
        let long = rate_of_a_wave_of(1e-4, Gas::HardSpheres);
        assert!((long - 1.0).abs() < 1e-7, "{long}");
        // And it is a root of the equation.
        let (stress, heat) = (2.0, 3.0);
        let rate = -ratio * stress * k * k;
        let left = rate
            + 1.0 / stress
            + 0.4 * k * k / (rate + 1.0 / heat)
            + 16.0 / 15.0 * stress * k * k
            + k * k / rate;
        assert!(left.abs() < 1e-12, "{left}");
        // A gas that is less viscous at its step is corrected by less.
        let thinner = rate_of_a_wave_over_that_of_a_long_one(k, 0.875 * stress, 0.9 * heat);
        assert!(thinner > ratio && thinner < 1.0);
    }
}
