//! Test 8: a beam through a slab of gas.
//!
//! A slab of Maxwell molecules between two walls at the temperature of the
//! gas. The wall at `x = 0` sends a share of the particles that hit it
//! back as a beam of one velocity, straight into the gas, and the flow is
//! left to settle. Measured: the share of the beam that arrives
//! unscattered at each depth, in the steady state. Against: the law of
//! exponential attenuation, `e^{-x/λ_b}`, with `λ_b` the mean free path of
//! the beam.
//!
//! # What is counted
//!
//! A particle is of the unscattered beam as long as its velocity into the
//! gas is the speed of the beam exactly: the wall gives it that, and a
//! collision takes it away. As in Test 1, the particles of the beam differ
//! by a millionth of the thermal speed along the wall, so that two of them
//! that collide are seen to have collided.
//!
//! The share at a depth is the number density of such particles there,
//! times the speed of the beam, over the beam that the wall sends out in a
//! unit of time, which is counted at the wall.
//!
//! # The exact answer
//!
//! A molecule of the beam collides at the rate `n ν`, whatever its speed:
//! these are Maxwell molecules. The beam heats the gas that it crosses, so
//! the number density is not even, and the exact answer is
//! `exp(-∫ n ν dx / c)` with the number density that the run itself has.
//! For a thin beam this is `e^{-x/λ_b}`, which is given beside it.
//!
//! # What a method is to give
//!
//! A step of the method leaves the share `Σ_{k ≤ m} (-ζ)^k / k!` of the
//! beam of a cell, Eq. (34), and `e^{-ζ}` for Bird's scheme. A particle of
//! the beam at a depth has been through one collision step for each step
//! of its flight, so the share there is that number to the power of the
//! steps: in place of `e^{-x/λ_b}`, a method gives `r^{x / c Δt}`. With
//! Strang's splitting the steps of a flight are counted from half a step
//! in, and the mean over a cell follows the exact answer where `r` does.

use std::collections::BTreeMap;

use hdsmc::Tally;
use hdsmc::math::exp;
use hdsmc::planes::{Beam, DiffuseWall, Ends, Planes, Side, Wall};

use crate::flow::{
    DENSITY, Gas, MEAN_FREE_PATH, Turns, notes_on_what_is_left_out, runs_of_every_case,
};
use crate::method::{InCells, Kept, Method};
use crate::request::{Flow, Request, methods_of_every_comparison, stream, stream_of};
use crate::result::{Counted, Curve, Line, Measured, Point, TestResult};
use crate::test_1::SPREAD_OF_THE_BEAM;

pub const TITLE: &str = "A beam through a slab of gas";
pub const GAS: &str = "Maxwell molecules";

const QUANTITY: &str = "the share of the beam that arrives unscattered";

/// What the test runs with, unless the request says otherwise: sized for a
/// browser.
pub fn settings() -> Flow {
    Flow {
        particles: 6_000,
        runs: 4,
        seed: 1,
        // Without the shortest of the three steps of every comparison,
        // which takes two thirds of the time and shows the least.
        collision_fractions: vec![0.3, 0.5],
        methods: methods_of_every_comparison(),
        time: 60.0,
        settle: 30.0,
        cells: 8,
        length: 16.0,
        gas: Gas::MaxwellMolecules,
        wall_speed: 0.0,
        wall_temperatures: [1.0, 1.0],
        turns: vec![Turns::Strang],
        short_step: 0.0,
        beam_share: 0.1,
        beam_speed: 4.0,
        wave_runs: 0,
        wave_length: 200.0,
        radii: [1.0, 2.0],
        wall_speeds: vec![1.0],
        height: 1.0,
        layers: 1,
    }
}

/// What one run measured.
struct Run {
    /// The unscattered particles of the beam in each cell, added up over
    /// the samples.
    of_the_beam: Vec<f64>,
    /// The particles of each cell, added up over the samples.
    particles: Vec<f64>,
    samples: f64,
    /// The particles that the wall sent out as its beam, and in what time.
    sent: f64,
    elapsed: f64,
    tally: Tally,
}

fn one_run(flow: &Flow, turns: Turns, method: Method, zeta: f64, seed: u64) -> Result<Run, String> {
    let source = DiffuseWall {
        temperature: flow.wall_temperatures[0],
        velocity: [0.0, 0.0],
        beam: Some(Beam {
            share: flow.beam_share,
            speed: flow.beam_speed,
            spread: SPREAD_OF_THE_BEAM,
        }),
    };
    let ends = Ends::Walls(
        Wall::Diffuse(source),
        Wall::Diffuse(DiffuseWall::at_rest(flow.wall_temperatures[1])),
    );
    let mut planes: Planes<Kept> = Planes::new(
        flow.length,
        flow.cells,
        ends,
        flow.length / flow.particles as f64,
    )
    .with_density(DENSITY);
    planes.fill(flow.particles, |_| ([0.0; 3], 1.0), &mut stream(seed, &[0]));

    let gas = Gas::MaxwellMolecules.model(1.0);
    let time_step = gas.time_step(zeta);
    let mut scheme = InCells::new(method, zeta);
    let mut rng = stream_of(seed, method, zeta, 0);
    let splitting = turns.splitting();
    let refused = |refused: hdsmc::planes::Refused| refused.to_string();

    for _ in 0..(flow.settle / time_step).ceil() as usize {
        planes
            .advance(&mut scheme, &gas, time_step, splitting, &mut rng)
            .map_err(refused)?;
    }
    planes.clear_counts();
    let steps = ((flow.time / time_step).round() as usize).max(1);
    let mut run = Run {
        of_the_beam: vec![0.0; flow.cells],
        particles: vec![0.0; flow.cells],
        samples: steps as f64,
        sent: 0.0,
        elapsed: steps as f64 * time_step,
        tally: Tally::new(),
    };
    for _ in 0..steps {
        planes
            .advance(&mut scheme, &gas, time_step, splitting, &mut rng)
            .map_err(refused)?;
        for (&position, velocity) in planes.positions().iter().zip(planes.velocities()) {
            let cell = planes.cell_of(position);
            run.particles[cell] += 1.0;
            if velocity[0] == flow.beam_speed {
                run.of_the_beam[cell] += 1.0;
            }
        }
    }
    run.sent = planes.exchange(Side::Low).beams as f64;
    run.tally = planes.tally().clone();
    if run.sent == 0.0 {
        return Err("the wall sent out no particle of the beam: the time is too short".to_string());
    }
    Ok(run)
}

/// The mean over each cell of the share of the beam that a method leaves,
/// when a step leaves `left(ζ)` of the beam of a cell whose collision
/// fraction is `ζ`.
///
/// `collision_fractions` are those of the cells. A particle at the depth
/// `x` left the wall the time `x / c` ago, and since then has been through
/// the collision steps of every time step of its flight, each in the cell
/// where it then was: with Strang's splitting the collisions are in the
/// middle of a time step, and with flight and collisions in turn at its
/// end, which is when the gas is looked at.
fn share_by_the_steps(
    collision_fractions: &[f64],
    width: f64,
    flight_of_a_step: f64,
    turns: Turns,
    left: impl Fn(f64) -> f64,
) -> Vec<f64> {
    const PLACES: usize = 64;
    // How far back from the look the latest collision step is, in steps.
    let latest = match turns {
        Turns::Strang => 0.5,
        Turns::InTurn => 0.0,
    };
    let cells = collision_fractions.len();
    let left_in: Vec<f64> = collision_fractions.iter().map(|&zeta| left(zeta)).collect();
    (0..cells)
        .map(|cell| {
            let mut sum = 0.0;
            for place in 0..PLACES {
                let depth = (cell as f64 + (place as f64 + 0.5) / PLACES as f64) * width;
                let mut share = 1.0;
                let mut back = latest * flight_of_a_step;
                while back <= depth {
                    let then = (((depth - back) / width) as usize).min(cells - 1);
                    share *= left_in[then];
                    back += flight_of_a_step;
                }
                sum += share;
            }
            sum / PLACES as f64
        })
        .collect()
}

/// The mean over each cell of `exp(-∫ n ν dx / c)`, for the number density
/// of the cells.
fn share_by_the_law(number_density: &[f64], width: f64, speed: f64) -> Vec<f64> {
    let mut depth = 0.0;
    number_density
        .iter()
        .map(|&n| {
            let through = n * width / speed;
            let share = if through > 0.0 {
                exp(-depth) * (1.0 - exp(-through)) / through
            } else {
                exp(-depth)
            };
            depth += through;
            share
        })
        .collect()
}

pub fn run(request: &Request) -> Result<TestResult, String> {
    let flow = request.flow(settings())?;
    let turns = flow.turns[0];
    let cases = flow.cases();
    let seeds = flow.seeds();
    let width = flow.length / flow.cells as f64;
    // A molecule of the beam collides once in a unit of time where the
    // number density is one.
    let path_of_the_beam = flow.beam_speed;

    let made = runs_of_every_case(cases.len(), &seeds, |case, seed| {
        let (method, zeta) = cases[case];
        one_run(&flow, turns, method, zeta, seed)
    });

    let mut curves = Vec::new();
    let mut refused = Vec::new();
    let mut density_of_all = vec![0.0; flow.cells];
    for (&(method, zeta), runs) in cases.iter().zip(&made) {
        let runs = match runs {
            Ok(runs) => runs,
            Err(why) => {
                refused.push((method, zeta, why.clone()));
                continue;
            }
        };
        let mut tally = Tally::new();
        // The number density of each cell, over all the runs of the case.
        let mut number_density = vec![0.0; flow.cells];
        for run in runs {
            tally.add_tally(&run.tally);
            for (density, particles) in number_density.iter_mut().zip(&run.particles) {
                *density += particles / run.samples * flow.cells as f64
                    / flow.particles as f64
                    / runs.len() as f64;
            }
        }
        for (all, density) in density_of_all.iter_mut().zip(&number_density) {
            *all += density;
        }
        let exact = share_by_the_law(&number_density, width, flow.beam_speed);
        // A step is given the particles of the cell less one.
        let one_particle = flow.cells as f64 / flow.particles as f64;
        let time_step = zeta;
        let collision_fractions: Vec<f64> = number_density
            .iter()
            .map(|n| (n - one_particle).max(0.0) * time_step)
            .collect();
        let predicted = share_by_the_steps(
            &collision_fractions,
            width,
            flow.beam_speed * time_step,
            turns,
            |zeta| method.leaves(zeta),
        );

        let points = (0..flow.cells)
            .map(|cell| {
                let shares: Vec<f64> = runs
                    .iter()
                    .map(|run| {
                        run.of_the_beam[cell] * flow.beam_speed * run.elapsed
                            / (run.samples * width * run.sent)
                    })
                    .collect();
                let off: Vec<f64> = shares.iter().map(|share| share - exact[cell]).collect();
                Point {
                    x: (cell as f64 + 0.5) * width / path_of_the_beam,
                    quantity: None,
                    measured: Measured::of(&shares),
                    exact: exact[cell],
                    predicted: Some(predicted[cell]),
                    off: Measured::of(&off),
                    pairs_for_each_particle: None,
                }
            })
            .collect();
        curves.push(Curve {
            quantity: QUANTITY.to_string(),
            method,
            label: method.label(),
            collision_fraction: Some(zeta),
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
    for density in &mut density_of_all {
        *density /= curves.len() as f64;
    }

    let depths: Vec<f64> = (0..flow.cells)
        .map(|cell| (cell as f64 + 0.5) * width / path_of_the_beam)
        .collect();
    let (thinnest, densest) = density_of_all
        .iter()
        .fold((f64::INFINITY, 0.0_f64), |(low, high), &n| {
            (low.min(n), high.max(n))
        });
    let mut notes = vec![
        format!(
            "The beam heats the gas that it crosses: the number density is between \
             {thinnest:.3} and {densest:.3} of its mean. The exact answer of each curve is \
             the law of attenuation with the number density of its own runs."
        ),
        "Each point is the mean over a cell, of the measurement and of both answers.".to_string(),
    ];
    notes.extend(notes_on_what_is_left_out(&flow.left_out(), &refused));
    let mut result = TestResult {
        test: 8,
        title: TITLE.to_string(),
        gas: GAS.to_string(),
        version: env!("CARGO_PKG_VERSION").to_string(),
        x: "depth into the gas, in mean free paths of the beam".to_string(),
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
            ("beam_share".to_string(), flow.beam_share),
            ("beam_speed".to_string(), flow.beam_speed),
            ("spread_of_the_beam".to_string(), SPREAD_OF_THE_BEAM),
            ("mean_free_path_of_the_beam".to_string(), path_of_the_beam),
            ("mean_free_path_of_the_gas".to_string(), MEAN_FREE_PATH),
            ("strang".to_string(), f64::from(turns == Turns::Strang)),
        ]),
        curves,
        lines: vec![
            Line {
                name: "the law of exponential attenuation, in a gas of even density".to_string(),
                quantity: None,
                method: None,
                collision_fraction: None,
                y: share_by_the_law(&vec![1.0; flow.cells], width, flow.beam_speed),
                x: depths.clone(),
            },
            Line {
                name: "the number density of the gas".to_string(),
                quantity: Some("number density".to_string()),
                method: None,
                collision_fraction: None,
                y: density_of_all,
                x: depths,
            },
        ],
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
    fn the_law_is_the_mean_of_the_exponential_over_each_cell() {
        // An even gas: the mean of e^{-x/4} over cells of width 2.
        let shares = share_by_the_law(&[1.0; 4], 2.0, 4.0);
        for (cell, share) in shares.iter().enumerate() {
            let (from, to) = (0.5 * cell as f64, 0.5 * (cell + 1) as f64);
            assert_close(*share, ((-from).exp() - (-to).exp()) / 0.5, 1e-14);
        }
        // A gas twice as dense in its second cell is twice as deep there.
        let shares = share_by_the_law(&[1.0, 2.0, 1.0], 2.0, 4.0);
        assert_close(
            shares[2],
            (-1.5_f64).exp() * (1.0 - (-0.5_f64).exp()) / 0.5,
            1e-14,
        );
        // An empty cell takes nothing from the beam.
        assert_close(share_by_the_law(&[0.0, 0.0], 2.0, 4.0)[1], 1.0, 0.0);
    }

    #[test]
    fn a_method_gives_its_share_to_the_power_of_the_steps_of_the_flight() {
        // The beam flies one cell in a step, and a step leaves 0.6.
        let width = 2.0;
        let in_turn = share_by_the_steps(&[0.5; 4], width, 2.0, Turns::InTurn, |_| 0.6);
        // Looked at after the collisions: one step in the first cell, two
        // in the second, and so on.
        for (cell, share) in in_turn.iter().enumerate() {
            assert_close(*share, 0.6_f64.powi(cell as i32 + 1), 1e-12);
        }
        // Strang's splitting: the collisions are half a step back, so the
        // first half of a cell has one step fewer than the second.
        let strang = share_by_the_steps(&[0.5; 4], width, 2.0, Turns::Strang, |_| 0.6);
        for (cell, share) in strang.iter().enumerate() {
            let before = 0.6_f64.powi(cell as i32);
            assert_close(*share, 0.5 * (before + 0.6 * before), 1e-12);
        }
        // With steps much shorter than a cell, and no error of the step,
        // it is the law itself.
        let fine = share_by_the_steps(&[0.002; 3], 2.0, 0.008, Turns::Strang, |zeta| exp(-zeta));
        let law = share_by_the_law(&[1.0; 3], 2.0, 4.0);
        for (share, law) in fine.iter().zip(&law) {
            assert_close(*share, *law, 2e-4);
        }
        // A cell twice as dense takes its own share.
        let uneven = share_by_the_steps(&[0.5, 1.0], width, 2.0, Turns::InTurn, |zeta| 1.0 - zeta);
        assert_close(uneven[1], 0.5 * 0.0, 1e-12);
    }
}
