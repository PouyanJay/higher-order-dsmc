//! Test 6: heat conduction between a hot and a cold wall.
//!
//! A gas at rest between two flat walls many mean free paths apart, one
//! hotter than the other. Once the flow is steady, the same heat crosses
//! every plane between the walls in a unit of time. The heat conduction
//! is that heat flux over the gradient of the temperature in the middle
//! half of the gap, away from the layers at the walls in which the
//! temperature of the gas jumps.
//!
//! With the viscosity of the same method at the same step, measured as in
//! Test 5 in a gas of the same cells sheared between the same two planes,
//! it gives the Prandtl number, `(5/2) μ / κ`.
//!
//! Against: the heat conduction of the gas from the theory of Chapman and
//! Enskog, a Prandtl number of 2/3 (0.661 for hard spheres), and the same
//! run at a step so short that the method no longer matters, made with
//! Bird's scheme.
//!
//! # How the heat conduction is taken from a run
//!
//! The heat flux is counted where it is exact: every particle that crosses
//! a face between two cells carries its energy over, and the gas between
//! two walls is at rest, so the energy that crosses in the whole run, over
//! the time of the run, is the heat flux.
//!
//! The heat conduction rises with the temperature, as `T^ω`. With an even
//! heat flux `q = -κ₁ T^ω dT/dx`, it is `T^{ω+1}` that is straight across
//! the gap, and the heat conduction at the temperature one is
//! `κ₁ = -(ω + 1) q / (d T^{ω+1} / dx)`. For Maxwell molecules the law of
//! Fourier holds in this flow whatever the gradient.
//!
//! # The jump of the temperature at a wall
//!
//! The gas at a wall is not at the temperature of the wall: carried on
//! to the wall, the straight line of the middle of the gap misses it by
//! the gradient there times a length, the jump length, as the velocity of
//! a sheared gas misses that of its wall by the slip length (Test 5). The
//! length goes as the mean free path of the gas at the wall, which is
//! `T^{ω+1/2} / p` of that of a gas of unit temperature and number density,
//! with `p = nT` the pressure. It is given for that gas, the mean of the
//! two walls, and the cylinders of Test 9 take it from here.
//!
//! # What a method is to give
//!
//! [`coefficient_by_the_step`], with the time step in relaxation times of
//! the heat flux: for Maxwell molecules the heat flux relaxes at a third
//! of the collision rate, `x = ζ/3`. The number density is higher at the
//! cold wall than at the hot one, and the collision fraction of a cell
//! with it: the `ζ` of a run is that of the mean number density, which is
//! that of the middle of the gap.

use std::collections::BTreeMap;
use std::f64::consts::PI;

use hdsmc::Tally;
use hdsmc::math::pow;
use hdsmc::planes::{DiffuseWall, Ends, Planes, Refused, Wall};

use crate::flow::{
    DENSITY, Gas, MEAN_FREE_PATH, Turns, coefficient_by_the_step, notes_on_what_is_left_out,
    runs_of_every_case, slope,
};
use crate::method::{InCells, Kept, Method};
use crate::request::{
    Flow, Request, methods_of_every_comparison, steps_of_every_comparison, stream, stream_of,
};
use crate::result::{Line, Measured, Point, TestResult};
use crate::test_5::{
    Case, HEATED, OF_THE_SHEARED_GAS, Sheared, cases_of, curves_along_the_step,
    lines_of_the_methods, sheared,
};

pub const TITLE: &str = "Heat conduction between a hot and a cold wall";
pub const GAS: &str = "Maxwell molecules, hard spheres";

const OF_THE_HEAT: &str = "the heat conduction, over that of the theory";
const PRANDTL: &str = "the Prandtl number";

/// What the test runs with, unless the request says otherwise: sized for
/// the runs that the article shows, which take minutes on a laptop.
///
/// The speed of the wall is that of the sheared gas which gives the
/// viscosity for the Prandtl number: zero, for the heat conduction alone.
pub fn settings() -> Flow {
    Flow {
        particles: 400_000,
        runs: 8,
        seed: 1,
        collision_fractions: steps_of_every_comparison(),
        methods: methods_of_every_comparison(),
        time: 1_300.0,
        settle: 600.0,
        cells: 200,
        length: 40.0,
        gas: Gas::MaxwellMolecules,
        wall_speed: 0.6,
        wall_temperatures: [1.1, 0.9],
        turns: vec![Turns::InTurn],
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

/// The jump length of Maxwell molecules at a wall that sends every
/// molecule back with its own temperature, for a gas of unit temperature
/// and number density: 5.41 (3.39 mean free paths), from the temperature
/// of the run at a very short step, 5.49 at the hot wall and 5.34 at the
/// cold one.
pub const JUMP_OF_MAXWELL_MOLECULES: f64 = 5.41;

/// The same for hard spheres: 3.36 (2.11 mean free paths), 3.49 at the
/// hot wall and 3.23 at the cold one. The linearised Boltzmann equation
/// has 2.4001 √π/2 mean free paths, which is 3.394 (Sone, Ohwada and
/// Aoki 1989).
pub const JUMP_OF_HARD_SPHERES: f64 = 3.36;

/// The same for the variable hard spheres of Tests 9 and 11: 4.37 ± 0.07
/// in 20 runs (2.74 mean free paths).
pub const JUMP_OF_VARIABLE_HARD_SPHERES: f64 = 4.37;

/// The jump length of a gas.
pub fn jump_of(gas: Gas) -> f64 {
    match gas {
        Gas::MaxwellMolecules => JUMP_OF_MAXWELL_MOLECULES,
        Gas::HardSpheres => JUMP_OF_HARD_SPHERES,
        Gas::VariableHardSpheres => JUMP_OF_VARIABLE_HARD_SPHERES,
    }
}

/// What one run of the heated gas measured.
struct Heated {
    /// The heat conduction at unit temperature.
    conduction: f64,
    heat_flux: f64,
    /// The jump length of a gas of unit temperature and number density.
    jump: f64,
    temperature: Vec<f64>,
    number_density: Vec<f64>,
    tally: Tally,
}

fn heated(flow: &Flow, method: Method, zeta: f64, seed: u64) -> Result<Heated, String> {
    let [low, high] = flow.wall_temperatures;
    let gas = flow.gas.model(HEATED * low.max(high));
    let time_step = gas.time_step(zeta);
    let ends = Ends::Walls(
        Wall::Diffuse(DiffuseWall::at_rest(low)),
        Wall::Diffuse(DiffuseWall::at_rest(high)),
    );
    let per_particle = flow.length / flow.particles as f64;
    let mut planes: Planes<Kept> =
        Planes::new(flow.length, flow.cells, ends, per_particle).with_density(DENSITY);
    let length = flow.length;
    planes.fill(
        flow.particles,
        |x| ([0.0; 3], low + (high - low) * x / length),
        &mut stream(seed, &[2]),
    );

    let mut scheme = InCells::new(method, zeta);
    let mut rng = stream_of(seed, method, zeta, 2);
    let splitting = flow.turns[0].splitting();
    let refused = |refused: Refused| refused.to_string();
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

    // The energy that crossed a face towards larger x: the same at every
    // face of a steady flow, so the mean of all of them.
    let faces = 1..flow.cells;
    let heat_flux = faces
        .clone()
        .map(|face| planes.crossed(face).energy)
        .sum::<f64>()
        / faces.len() as f64
        * per_particle
        / elapsed;

    let exponent = flow.gas.exponent();
    let temperature: Vec<f64> = (0..flow.cells)
        .map(|cell| profile.temperature(cell))
        .collect();
    let middle = flow.cells / 4..flow.cells - flow.cells / 4;
    let places: Vec<f64> = middle.clone().map(|cell| planes.middle_of(cell)).collect();
    let raised: Vec<f64> = middle
        .clone()
        .map(|cell| pow(temperature[cell], exponent + 1.0))
        .collect();
    let number_density: Vec<f64> = (0..flow.cells)
        .map(|cell| profile.number_density(cell))
        .collect();
    let slope = slope(&places, &raised);

    // The line of the middle of the gap, carried on to each wall.
    let mean = |of: &[f64]| of.iter().sum::<f64>() / of.len() as f64;
    let pressure = middle
        .clone()
        .map(|cell| number_density[cell] * temperature[cell])
        .sum::<f64>()
        / middle.len() as f64;
    let at_zero = mean(&raised) - slope * mean(&places);
    let jump_at = |wall: f64, place: f64, into_the_gas: f64| {
        let of_the_gas = pow(at_zero + slope * place, 1.0 / (exponent + 1.0));
        let gradient = into_the_gas * slope / ((exponent + 1.0) * pow(of_the_gas, exponent));
        (of_the_gas - wall) * pressure / (pow(of_the_gas, exponent + 0.5) * gradient)
    };
    Ok(Heated {
        conduction: -(exponent + 1.0) * heat_flux / slope,
        heat_flux,
        jump: 0.5 * (jump_at(low, 0.0, 1.0) + jump_at(high, flow.length, -1.0)),
        number_density,
        temperature,
        tally: planes.tally().clone(),
    })
}

/// The ratios to the theory of each case that was run, with what its
/// collision steps counted, and the cases that were refused.
fn measured_of<R>(
    cases: &[Case],
    made: &[Result<Vec<R>, String>],
    over_the_theory: impl Fn(&R) -> f64,
    tally_of: impl Fn(&R) -> &Tally,
    what: &str,
    left_out: &mut Vec<(Method, f64, String)>,
) -> Vec<Option<(Vec<f64>, Tally)>> {
    cases
        .iter()
        .zip(made)
        .map(|(case, runs)| match runs {
            Ok(runs) => {
                let mut tally = Tally::new();
                runs.iter().for_each(|run| tally.add_tally(tally_of(run)));
                Some((runs.iter().map(&over_the_theory).collect(), tally))
            }
            Err(why) => {
                left_out.push((case.method, case.zeta, format!("{what}{why}")));
                None
            }
        })
        .collect()
}

pub fn run(request: &Request) -> Result<TestResult, String> {
    let flow = request.flow(settings())?;
    let cases = cases_of(&flow);
    let seeds = flow.seeds();
    let gas = flow.gas;
    let theory = gas.conduction();
    let hottest = HEATED * flow.wall_temperatures[0].max(flow.wall_temperatures[1]);
    let step_of_unit_fraction = gas.model(hottest).time_step(1.0);
    let of_the_heat = |method: Method, zeta: f64| {
        coefficient_by_the_step(
            method,
            zeta * step_of_unit_fraction / gas.time_of_the_heat_flux(),
        )
    };
    let of_the_stress = |method: Method, zeta: f64| {
        coefficient_by_the_step(
            method,
            zeta * step_of_unit_fraction / gas.time_of_the_stress(),
        )
    };
    let mut left_out = Vec::new();

    // The heated gas.
    let made = runs_of_every_case(cases.len(), &seeds, |case, seed| {
        heated(&flow, cases[case].method, cases[case].zeta, seed)
    });
    let conduction = measured_of(
        &cases,
        &made,
        |run: &Heated| run.conduction / theory,
        |run| &run.tally,
        "",
        &mut left_out,
    );
    // The flow that is shown: that of the very short step, if there is
    // one, and else the first that was run.
    let shown = cases
        .iter()
        .zip(&made)
        .filter_map(|(case, runs)| runs.as_ref().ok().map(|runs| (case, runs)))
        .max_by_key(|(case, _)| case.at_a_very_short_step)
        .map(|(_, runs)| runs);
    let Some(shown) = shown else {
        return Err(match left_out.first() {
            Some((_, _, why)) => format!("every run was refused: {why}"),
            None => "no method takes a step that is asked for".to_string(),
        });
    };
    let mut curves = curves_along_the_step(OF_THE_HEAT, &cases, &conduction, of_the_heat);
    let mut lines = lines_of_the_methods(&flow, OF_THE_HEAT, of_the_heat);

    // The same gas sheared between walls at the mean of the two
    // temperatures, for its viscosity and the Prandtl number. Its hard
    // spheres have the bound of the heated gas, so that a step is as long
    // in both flows.
    if flow.wall_speed > 0.0 {
        let both_walls = 0.5 * (flow.wall_temperatures[0] + flow.wall_temperatures[1]);
        let to_shear = Flow {
            wall_temperatures: [both_walls, both_walls],
            ..flow.clone()
        };
        let sheared_made = runs_of_every_case(cases.len(), &seeds, |case, seed| {
            sheared(
                &to_shear,
                hottest,
                cases[case].method,
                cases[case].zeta,
                seed,
            )
        });
        let viscosity = measured_of(
            &cases,
            &sheared_made,
            |run: &Sheared| run.viscosity / gas.viscosity(),
            |run| &run.tally,
            "the sheared gas: ",
            &mut left_out,
        );
        curves.extend(curves_along_the_step(
            OF_THE_SHEARED_GAS,
            &cases,
            &viscosity,
            of_the_stress,
        ));
        lines.extend(lines_of_the_methods(
            &flow,
            OF_THE_SHEARED_GAS,
            of_the_stress,
        ));

        // The Prandtl number, run by run.
        let prandtl: Vec<Option<(Vec<f64>, Tally)>> = conduction
            .iter()
            .zip(&viscosity)
            .map(|(conduction, viscosity)| {
                let (conduction, heated) = conduction.as_ref()?;
                let (viscosity, sheared) = viscosity.as_ref()?;
                let mut tally = heated.clone();
                tally.add_tally(sheared);
                Some((
                    viscosity
                        .iter()
                        .zip(conduction)
                        .map(|(viscosity, conduction)| viscosity / conduction)
                        .collect(),
                    tally,
                ))
            })
            .collect();
        let by_the_step = |method: Method, zeta: f64| {
            gas.prandtl() * of_the_stress(method, zeta) / of_the_heat(method, zeta)
        };
        // The curves are made as ratios to the theory, and then written as
        // the Prandtl number itself.
        let mut of_prandtl = curves_along_the_step(PRANDTL, &cases, &prandtl, |method, zeta| {
            of_the_stress(method, zeta) / of_the_heat(method, zeta)
        });
        for curve in &mut of_prandtl {
            for point in &mut curve.points {
                *point = in_prandtl_numbers(point, gas.prandtl());
            }
        }
        curves.extend(of_prandtl);
        lines.extend(lines_of_the_methods(&flow, PRANDTL, by_the_step));
    }

    let mean_of =
        |of: &dyn Fn(&Heated) -> f64| shown.iter().map(of).sum::<f64>() / shown.len() as f64;
    let across: Vec<f64> = (0..flow.cells)
        .map(|cell| (cell as f64 + 0.5) / flow.cells as f64)
        .collect();
    let temperature: Vec<f64> = (0..flow.cells)
        .map(|cell| mean_of(&|run| run.temperature[cell]))
        .collect();
    let number_density: Vec<f64> = (0..flow.cells)
        .map(|cell| mean_of(&|run| run.number_density[cell]))
        .collect();
    let middle = flow.cells / 4..flow.cells - flow.cells / 4;
    let (thinnest, densest) = number_density[middle.clone()]
        .iter()
        .fold((f64::INFINITY, 0.0_f64), |(low, high), &n| {
            (low.min(n), high.max(n))
        });
    let densest_of_all = number_density.iter().fold(0.0_f64, |high, &n| high.max(n));
    let width = flow.length / flow.cells as f64;

    lines.push(Line {
        name: "the temperature of the gas".to_string(),
        quantity: Some("temperature across the gap".to_string()),
        method: None,
        collision_fraction: None,
        y: temperature.clone(),
        x: across.clone(),
    });
    lines.push(Line {
        name: "the number density of the gas".to_string(),
        quantity: Some("number density across the gap".to_string()),
        method: None,
        collision_fraction: None,
        y: number_density,
        x: across,
    });

    let mut notes = vec![
        format!(
            "The gas is {}. The heat conduction of the theory is {theory:.6} at unit \
             temperature, its Prandtl number {:.4}, and a step of the collision fraction ζ is \
             {step_of_unit_fraction:.4} ζ mean collision times long.",
            gas.name(),
            gas.prandtl(),
        ),
        format!(
            "The heat flux is counted at the faces between the cells, over the whole run: \
             {:.5}. The gradient is that of the middle half of the gap, where the temperature \
             goes from {:.3} to {:.3} and the number density from {thinnest:.3} to \
             {densest:.3} of its mean; the densest cell of the gap has {densest_of_all:.3}.",
            mean_of(&|run| run.heat_flux),
            temperature[middle.start],
            temperature[middle.end - 1],
        ),
        format!(
            "A cell is {:.3} mean free paths wide. Cells of that width raise the heat \
             conduction of a particle method by some {:.2}%, whatever the collision step \
             (Alexander, Garcia and Alder 1998, for hard spheres): the same in every run of \
             this test.",
            width / MEAN_FREE_PATH,
            100.0 * 32.0 / (225.0 * PI) * (width / MEAN_FREE_PATH) * (width / MEAN_FREE_PATH),
        ),
    ];
    notes.push(format!(
        "Carried on to the walls, the line of the middle of the gap misses their temperatures by \
         its gradient there times a jump length of {:.2}, for a gas of unit temperature and \
         number density ({:.2} mean free paths): the mean of the two walls, in the run {}.",
        mean_of(&|run| run.jump),
        mean_of(&|run| run.jump) / MEAN_FREE_PATH,
        if cases.iter().any(|case| case.at_a_very_short_step) {
            "at a very short step"
        } else {
            "that is shown"
        },
    ));
    notes.extend(notes_on_what_is_left_out(&flow.left_out(), &left_out));

    let mut result = TestResult {
        test: 6,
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
            (
                "temperature_of_the_wall_at_0".to_string(),
                flow.wall_temperatures[0],
            ),
            (
                "temperature_of_the_other_wall".to_string(),
                flow.wall_temperatures[1],
            ),
            ("wall_speed".to_string(), flow.wall_speed),
            ("short_step".to_string(), flow.short_step),
            ("mean_free_path".to_string(), MEAN_FREE_PATH),
            ("heat_conduction_of_the_theory".to_string(), theory),
            ("prandtl_number_of_the_theory".to_string(), gas.prandtl()),
            (
                "time_of_the_heat_flux".to_string(),
                gas.time_of_the_heat_flux(),
            ),
            (
                "time_step_of_unit_collision_fraction".to_string(),
                step_of_unit_fraction,
            ),
            ("heat_flux".to_string(), mean_of(&|run| run.heat_flux)),
            ("jump".to_string(), mean_of(&|run| run.jump)),
            ("error_of_the_jump".to_string(), {
                let mean = mean_of(&|run| run.jump);
                let squares: f64 = shown
                    .iter()
                    .map(|run| (run.jump - mean) * (run.jump - mean))
                    .sum();
                (squares / (shown.len() * (shown.len() - 1).max(1)) as f64).sqrt()
            }),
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

/// A point made as a ratio to the theory, written as the number itself.
fn in_prandtl_numbers(point: &Point, theory: f64) -> Point {
    let scaled = |measured: &Measured| Measured {
        mean: measured.mean * theory,
        spread: measured.spread * theory,
        error: measured.error * theory,
        runs: measured.runs,
    };
    Point {
        x: point.x,
        quantity: None,
        measured: scaled(&point.measured),
        exact: theory,
        predicted: point.predicted.map(|predicted| predicted * theory),
        off: scaled(&point.off),
        pairs_for_each_particle: None,
    }
}
