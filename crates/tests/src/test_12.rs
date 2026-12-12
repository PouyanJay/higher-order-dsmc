//! Test 12: a mixture spun up.
//!
//! A cylinder filled with equal parts of argon and helium at rest, at the
//! temperature of its wall. At the time zero the cylinder starts to spin.
//! The wall drags the gas with it, layer by layer towards the axis, and
//! in the turning gas the heavier argon gathers at the wall. Measured:
//! how nearly the gas turns with the cylinder and how far the two gases
//! have come apart, along the run; the time that each takes; and the gas
//! at the end of the run.
//!
//! Against: the final state, which is known exactly; the times that the
//! viscosity and the diffusion coefficient predict; and the same run at a
//! step so short that the method no longer matters, made with Bird's
//! scheme.
//!
//! # The final state
//!
//! Each gas turns with the cylinder as one body at the temperature of
//! the wall, denser farther out by the law of a centrifuge with its own
//! mass, and with as many atoms as were filled:
//!
//! ```text
//! n_s(r) ∝ exp(A_s r²/R²),    A_s = m_s U² / 2kT,
//! ```
//!
//! with `U` the speed of the wall. The mean of `r²/R²` over the atoms of
//! a gas goes from `1/2` to `X_s = 1/(1 - e^{-A_s}) - 1/A_s`, and the two
//! gases have come apart by `X_argon - X_helium`: the mean of `r²/R²`
//! over the atoms of argon, less that over the atoms of helium.
//!
//! # The two times
//!
//! How nearly the gas turns with the cylinder is its angular momentum,
//! over that of the same gas, atom for atom where it is, turning with
//! the cylinder as one body: it goes from 0 to 1. The time of the
//! spin-up is the time integral of what it still lacks of 1, and the
//! time of the separation the same of how far the gases have come apart,
//! over the final value. For an approach that is one exponential these
//! are its time constant.
//!
//! # What the viscosity and the diffusion predict
//!
//! The equations of a gas that turns slowly ([`slow_rotation`]): the
//! rate of turning `Ω = v/r` spreads inwards from the wall by the
//! viscosity, with the gas slipping at the wall, and the share of argon
//! `c` is driven outwards by the turning and spread by diffusion,
//!
//! ```text
//! ∂v/∂t = (ν/r²) ∂/∂r (r³ ∂Ω/∂r),        v = U - ℓ R ∂Ω/∂r at the wall,
//! ∂c/∂t = (1/r) ∂/∂r [ r D (∂c/∂r - c (1 - c) (m₁ - m₂) Ω² r / kT) ].
//! ```
//!
//! `ν` is the viscosity of the mixture in equal parts
//! ([`crate::mixture::viscosity`]), `D` the diffusion coefficient of
//! Test 7, and `ℓ` the slip length of one gas of that viscosity. They
//! leave out what a fast rotation adds: the gas is pressed to the wall,
//! where it is 1.3 times as dense at the end, by a wave of sound that
//! takes as long as the spin-up itself, and it is heated while it is
//! sheared. And the slip is a third of the time of the spin-up in a
//! cylinder this small, so that what the slip length of a mixture is off
//! by counts. So the equations give the two times to within a tenth or
//! two and no better, and the gas itself is the run at a very short
//! step.
//!
//! # What a method is to give
//!
//! The times of the run at a very short step, longer or shorter by as
//! much as the equations make them with the viscosity and the diffusion
//! coefficient that the method has at its step: the viscosity of
//! [`crate::mixture::viscosity_by_the_step`], and the diffusion
//! coefficient of Test 13, which depends on the share of argon.
//!
//! # The step, and the size
//!
//! The gas is densest at the wall at the end of the run, and the
//! collision fraction of a cell is largest there. A step of the
//! collision fraction `ζ` of this test is `Δt = ζ / (κ₁₂ n_wall)`, with
//! `n_wall` the number density at the wall in the final state.
//!
//! The cylinder of the article has a radius of a metre at 2.76 Pa, a
//! thousand mean free paths of the argon, and its wall moves at 3.6
//! thermal speeds: the argon ends 160 000 times denser at the wall than
//! at the axis. The test is run scaled down, in a cylinder with a radius
//! of some tens of mean free paths whose wall moves at one thermal speed
//! (Section 11 of the build plan).
//!
//! # A fast rotation
//!
//! Asked for with the speed of the article's wall, in a cylinder small
//! enough for its shells to be thinner than the layer of argon at the
//! wall, the test shows the separation of the article: the final state
//! is exact at any speed, and every method is to end in it. The
//! equations of a slow rotation do not hold there, and the result says
//! so ([`FAST`]).

use std::collections::BTreeMap;
use std::f64::consts::PI;

use hdsmc::Tally;
use hdsmc::cylinders::{Cylinder, Cylinders, Ends, Refused, Shape, Shells, Walls};
use hdsmc::math::exp;

use crate::flow::{
    DENSITY, Gas, Turns, coefficient_by_the_step, notes_on_what_is_left_out, runs_of_every_case,
};
use crate::method::{InCells, Kept, Method};
use crate::mixture::{
    ARGON, HELIUM, diffusion_coefficient, masses, maxwell_molecules, rate_of_the_drift, rates,
    viscosity, viscosity_by_the_step,
};
use crate::request::{
    Flow, Request, methods_of_every_comparison, steps_of_every_comparison, stream, stream_of,
};
use crate::result::{Counted, Curve, Line, Measured, Point, TestResult};

pub const TITLE: &str = "A mixture spun up";
pub const GAS: &str = "argon and helium";

pub(crate) const TURNED: &str =
    "the angular momentum of the gas, over that of the gas turning with the cylinder";
pub(crate) const APART: &str = "how far the two gases have come apart, over the final value";
pub(crate) const SPIN_UP: &str = "the time of the spin-up";
pub(crate) const SEPARATION: &str = "the time of the separation";
pub(crate) const DENSITY_AT_THE_END: &str =
    "the number density at the end of the run, over that filled";
pub(crate) const TURNING_AT_THE_END: &str =
    "the rate of turning at the end of the run, over that of the cylinder";

/// The share of argon among the molecules that are filled.
pub const ARGON_FILLED: f64 = 0.5;

/// How often a run is looked at, evenly over its time.
pub const LOOKS: usize = 80;

/// The gas at the end of the run is the mean over this last part of it.
pub const AT_THE_END: f64 = 0.1;

/// The shells that the gas at the end of the run is shown in, at the most.
pub const RINGS: usize = 25;

/// The slip length of a gas at a wall that sends every molecule back with
/// its own temperature and velocity, over `ν √(π m / 2kT)`: 1.146 for
/// hard spheres and within a part in a hundred of it for others (the
/// sheared gas of Test 5 has 1.12 at a very short step).
pub const SLIP: f64 = 1.146;

/// A rotation is fast if the argon ends more than this many times denser
/// at the wall than at the axis. The equations of a slow rotation are
/// then far from the gas.
pub const FAST: f64 = 10.0;

/// The cells that the equations of a slow rotation are solved on.
const PLACES: usize = 100;

/// What the test runs with, unless the request says otherwise: sized for
/// the runs that the article shows, which take minutes on a laptop.
pub fn settings() -> Flow {
    Flow {
        particles: 200_000,
        runs: 16,
        seed: 1,
        collision_fractions: steps_of_every_comparison(),
        methods: methods_of_every_comparison(),
        time: 800.0,
        settle: 0.0,
        cells: 100,
        length: 40.0,
        gas: Gas::MaxwellMolecules,
        wall_speed: 1.0,
        wall_temperatures: [1.0, 1.0],
        turns: vec![Turns::Strang],
        short_step: 0.05,
        beam_share: 0.1,
        beam_speed: 4.0,
        wave_runs: 0,
        wave_length: 100.0,
        radii: [0.0, 50.0],
        wall_speeds: vec![1.0],
        height: 1.0,
        layers: 1,
    }
}

/// `A_s = m_s U² / 2kT` of the two gases: how much denser each ends at
/// the wall than at the axis, as an exponent.
pub fn exponents(wall_speed: f64, temperature: f64) -> [f64; 2] {
    masses().map(|mass| 0.5 * mass * wall_speed * wall_speed / temperature)
}

/// The mean of `r²/R²` over the atoms of a gas in the final state:
/// `1/(1 - e^{-A}) - 1/A`, and a half for a gas that is not pressed
/// outwards at all.
pub fn mean_square_radius(exponent: f64) -> f64 {
    if exponent.abs() < 1e-6 {
        return 0.5 + exponent / 12.0;
    }
    1.0 / (1.0 - exp(-exponent)) - 1.0 / exponent
}

/// The number density of a gas in the final state at the radius `r/R`,
/// over that filled: `A e^{A r²/R²} / (e^A - 1)`.
pub fn density_in_the_end(exponent: f64, radius: f64) -> f64 {
    if exponent.abs() < 1e-6 {
        return 1.0 + exponent * (radius * radius - 0.5);
    }
    exponent * exp(exponent * (radius * radius - 1.0)) / (1.0 - exp(-exponent))
}

/// The mean number density of a gas in the final state between the radii
/// `from` and `to`, over that filled.
pub fn density_in_the_end_between(exponent: f64, from: f64, to: f64) -> f64 {
    if exponent.abs() < 1e-6 {
        return 1.0 + exponent * (0.5 * (from * from + to * to) - 0.5);
    }
    (exp(exponent * (to * to - 1.0)) - exp(exponent * (from * from - 1.0)))
        / ((to * to - from * from) * (1.0 - exp(-exponent)))
}

/// The number density of the two gases together at the wall in the final
/// state, over that filled.
pub fn density_at_the_wall(wall_speed: f64, temperature: f64) -> f64 {
    let [of_argon, of_helium] = exponents(wall_speed, temperature);
    ARGON_FILLED * density_in_the_end(of_argon, 1.0)
        + (1.0 - ARGON_FILLED) * density_in_the_end(of_helium, 1.0)
}

/// What the equations of a slow rotation are solved with.
#[derive(Debug, Clone, Copy)]
pub struct Slow<V: Fn(f64) -> f64, D: Fn(f64) -> f64> {
    /// The radius of the cylinder.
    pub radius: f64,
    /// The speed of its wall.
    pub wall_speed: f64,
    /// `kT` of the wall.
    pub temperature: f64,
    /// The kinematic viscosity of the gas, where argon is a share of it.
    pub viscosity: V,
    /// The diffusion coefficient, where argon is a share of the gas.
    pub diffusion: D,
    /// The slip length at the wall.
    pub slip: f64,
}

/// What the equations of a slow rotation give at one time.
#[derive(Debug, Clone, PartialEq)]
pub struct Turned {
    /// The angular momentum of the gas, over that of the gas turning with
    /// the cylinder as one body.
    pub turned: f64,
    /// The mean of `r²/R²` over the argon, less that over the helium.
    pub apart: f64,
}

/// Solves the equations of a gas that turns slowly (the head of this
/// file) from a gas at rest in equal parts, and gives the gas at each of
/// `times`, which are in order.
pub fn slow_rotation<V: Fn(f64) -> f64, D: Fn(f64) -> f64>(
    of: &Slow<V, D>,
    times: &[f64],
) -> Vec<Turned> {
    let width = of.radius / PLACES as f64;
    let middle = |place: usize| (place as f64 + 0.5) * width;
    let lighter = masses()[ARGON] - masses()[HELIUM];
    let viscosity = (of.viscosity)(ARGON_FILLED);
    let largest = (0..=20)
        .map(|part| (of.diffusion)(part as f64 / 20.0))
        .fold(viscosity, f64::max);
    // The innermost cell is the stiffest: its outer surface is eight
    // times its own r³.
    let step = 0.05 * width * width / largest;
    let mut turning = vec![0.0; PLACES];
    let mut share = vec![ARGON_FILLED; PLACES];
    let mut of_turning = vec![0.0; PLACES + 1];
    let mut of_share = vec![0.0; PLACES + 1];
    let mut time = 0.0;
    let mut given = Vec::with_capacity(times.len());
    for &at in times {
        while time + 0.5 * step < at {
            for face in 1..PLACES {
                let radius = face as f64 * width;
                of_turning[face] =
                    viscosity * radius * radius * radius * (turning[face] - turning[face - 1])
                        / width;
                let between = 0.5 * (share[face] + share[face - 1]);
                let rate = 0.5 * (turning[face] + turning[face - 1]);
                of_share[face] = radius
                    * (of.diffusion)(between)
                    * ((share[face] - share[face - 1]) / width
                        - between * (1.0 - between) * lighter * rate * rate * radius
                            / of.temperature);
            }
            // At the wall the gas slips: its rate of turning there is
            // that of the wall less ℓ ∂Ω/∂r.
            of_turning[PLACES] = viscosity
                * of.radius
                * of.radius
                * of.radius
                * (of.wall_speed / of.radius - turning[PLACES - 1])
                / (0.5 * width + of.slip);
            for place in 0..PLACES {
                let radius = middle(place);
                turning[place] += step * (of_turning[place + 1] - of_turning[place])
                    / (radius * radius * radius * width);
                share[place] += step * (of_share[place + 1] - of_share[place]) / (radius * width);
            }
            time += step;
        }
        given.push(look_at(of, &turning, &share));
    }
    given
}

fn look_at<V: Fn(f64) -> f64, D: Fn(f64) -> f64>(
    of: &Slow<V, D>,
    turning: &[f64],
    share: &[f64],
) -> Turned {
    let width = of.radius / PLACES as f64;
    let (mut momentum, mut as_one_body) = (0.0, 0.0);
    // Σ r, Σ r³ over the argon and over the helium.
    let mut sums = [[0.0; 2]; 2];
    for place in 0..PLACES {
        let radius = (place as f64 + 0.5) * width;
        let cube = radius * radius * radius;
        momentum += cube * turning[place];
        as_one_body += cube * of.wall_speed / of.radius;
        for (gas, share) in [share[place], 1.0 - share[place]].into_iter().enumerate() {
            sums[gas][0] += share * radius;
            sums[gas][1] += share * cube;
        }
    }
    let square = |gas: usize| sums[gas][1] / (sums[gas][0] * of.radius * of.radius);
    Turned {
        turned: momentum / as_one_body,
        apart: square(ARGON) - square(HELIUM),
    }
}

/// How far the two gases are apart at the end, by the equations of a slow
/// rotation: the gas turns with the cylinder, the number density of the
/// two together is as it was filled, and the share of argon `c` has
/// `c / (1 - c) ∝ exp((A₁ - A₂) r²/R²)` with as much argon as was filled.
pub fn apart_in_the_end_of_a_slow_rotation(wall_speed: f64, temperature: f64) -> f64 {
    let [of_argon, of_helium] = exponents(wall_speed, temperature);
    let difference = of_argon - of_helium;
    // Along x = r²/R², of which every part holds as many atoms.
    let places = 2000;
    let share_at = |shift: f64, place: usize| {
        let x = (place as f64 + 0.5) / places as f64;
        1.0 / (1.0 + exp(-(shift + difference * (x - 0.5))))
    };
    // The shift that leaves as much argon as was filled: by halving.
    let (mut low, mut high) = (-difference.abs() - 1.0, difference.abs() + 1.0);
    for _ in 0..60 {
        let shift = 0.5 * (low + high);
        let argon = (0..places).map(|place| share_at(shift, place)).sum::<f64>() / places as f64;
        if argon < ARGON_FILLED {
            low = shift;
        } else {
            high = shift;
        }
    }
    let shift = 0.5 * (low + high);
    let (mut argon, mut helium) = ([0.0; 2], [0.0; 2]);
    for place in 0..places {
        let x = (place as f64 + 0.5) / places as f64;
        let share = share_at(shift, place);
        argon[0] += share;
        argon[1] += share * x;
        helium[0] += 1.0 - share;
        helium[1] += (1.0 - share) * x;
    }
    argon[1] / argon[0] - helium[1] / helium[0]
}

/// The time that a quantity takes to come to its final value: the time
/// integral of what it still lacks, as a share of the final value.
/// `over_the_final` is the quantity over its final value at each of
/// `times`.
pub fn time_taken(times: &[f64], over_the_final: &[f64]) -> f64 {
    times
        .windows(2)
        .zip(over_the_final.windows(2))
        .map(|(time, value)| (time[1] - time[0]) * (1.0 - 0.5 * (value[0] + value[1])))
        .sum()
}

/// What one run measured.
struct Run {
    /// The time of each look.
    times: Vec<f64>,
    /// How nearly the gas turns with the cylinder at each look: its
    /// angular momentum, over that of the same gas turning with the
    /// cylinder as one body.
    turned: Vec<f64>,
    /// How far the two gases are apart at each look, over the final value.
    apart: Vec<f64>,
    /// At the end of the run, in each ring: the number density of each
    /// gas over that filled, and its rate of turning over that of the
    /// cylinder.
    density: [Vec<f64>; 2],
    turning: [Vec<f64>; 2],
    tally: Tally,
}

/// The number of rings, and of shells in each.
fn rings_of(flow: &Flow) -> (usize, usize) {
    let shells_of_a_ring = flow.cells.div_ceil(RINGS);
    (flow.cells.div_ceil(shells_of_a_ring), shells_of_a_ring)
}

/// The time step of the collision fraction `zeta`.
fn time_step_of(flow: &Flow, zeta: f64) -> f64 {
    zeta / (rates()[1] * density_at_the_wall(flow.wall_speed, flow.wall_temperatures[1]))
}

fn one_run(flow: &Flow, turns: Turns, method: Method, zeta: f64, seed: u64) -> Result<Run, String> {
    let gas = maxwell_molecules();
    let masses = masses();
    let temperature = flow.wall_temperatures[1];
    let radius = flow.radii[1];
    let time_step = time_step_of(flow, zeta);
    let shape = Shape {
        inner_radius: 0.0,
        outer_radius: radius,
        height: flow.height,
        shells: flow.cells,
        layers: 1,
        spacing: Shells::EqualWidth,
    };
    let walls = Walls {
        inner: Cylinder::Specular,
        outer: Cylinder::turning(temperature, flow.wall_speed),
        ends: Ends::Periodic,
    };
    let per_particle = PI * radius * radius * flow.height / flow.particles as f64;
    let mut cylinders: Cylinders<Kept> = Cylinders::new(shape, walls, per_particle)
        .with_density(DENSITY)
        .of_gases(&masses);
    // The two gases at rest, evenly over the cylinder, at the temperature
    // of the wall.
    let mut start = stream(seed, &[12]);
    let of_argon = (flow.particles as f64 * ARGON_FILLED).round() as usize;
    for particle in 0..flow.particles {
        let gas = if particle < of_argon { ARGON } else { HELIUM };
        let spread = (temperature / masses[gas]).sqrt();
        let velocity = [
            spread * start.normal(),
            spread * start.normal(),
            spread * start.normal(),
        ];
        cylinders.add_of_gas(
            gas,
            (radius * start.uniform().sqrt()).min(radius),
            flow.height * start.uniform(),
            velocity,
        );
    }
    let counts = [of_argon as f64, (flow.particles - of_argon) as f64];

    // The final values.
    let exponents = exponents(flow.wall_speed, temperature);
    let squares = exponents.map(mean_square_radius);
    let apart_in_the_end = squares[ARGON] - squares[HELIUM];

    let mut scheme = InCells::new(method, zeta);
    let mut rng = stream_of(seed, method, zeta, 12 + turns as u64);
    let steps = ((flow.time / time_step).round() as usize).max(LOOKS);
    let from = steps - ((AT_THE_END * steps as f64).round() as usize).max(1);
    let mut profiles = [cylinders.profile(), cylinders.profile()];
    let (mut times, mut turned, mut apart) = (Vec::new(), Vec::new(), Vec::new());
    let mut look = 0;
    for step in 0..=steps {
        if step > 0 {
            cylinders
                .advance(&mut scheme, &gas, time_step, turns.splitting(), &mut rng)
                .map_err(|refused: Refused| refused.to_string())?;
        }
        if step * LOOKS >= look * steps {
            look += 1;
            let mut momentum = 0.0;
            let mut sums = [0.0; 2];
            for ((&at, velocity), &gas) in cylinders
                .radii()
                .iter()
                .zip(cylinders.velocities())
                .zip(cylinders.gases())
            {
                momentum += masses[gas as usize] * at * velocity[1];
                sums[gas as usize] += at * at;
            }
            // The angular momentum that the gas would have where it is
            // now, turning with the cylinder as one body.
            let as_one_body = (masses[ARGON] * sums[ARGON] + masses[HELIUM] * sums[HELIUM])
                * flow.wall_speed
                / radius;
            times.push(step as f64 * time_step);
            turned.push(momentum / as_one_body);
            apart.push(
                (sums[ARGON] / counts[ARGON] - sums[HELIUM] / counts[HELIUM])
                    / (radius * radius * apart_in_the_end),
            );
        }
        if step > from {
            for (gas, profile) in profiles.iter_mut().enumerate() {
                cylinders.sample_gas(gas, profile);
            }
        }
    }

    let (rings, shells_of_a_ring) = rings_of(flow);
    let mut density = [vec![0.0; rings], vec![0.0; rings]];
    let mut turning = [vec![0.0; rings], vec![0.0; rings]];
    for gas in 0..2 {
        let profile = &profiles[gas];
        // The atoms of the gas that a unit of volume holds as it is
        // filled, in model particles for each sample.
        let filled = counts[gas] * profile.samples() as f64 / (PI * radius * radius * flow.height);
        for ring in 0..rings {
            let shells = ring * shells_of_a_ring..((ring + 1) * shells_of_a_ring).min(flow.cells);
            let (mut particles, mut volume, mut around, mut as_one_body) = (0.0, 0.0, 0.0, 0.0);
            for shell in shells {
                let held = profile.particles(shell);
                particles += held;
                volume += cylinders.volume_of(shell);
                if held > 0.0 {
                    around += held * profile.velocity(shell)[1];
                    as_one_body += held * flow.wall_speed * cylinders.radius_of(shell) / radius;
                }
            }
            density[gas][ring] = particles / (volume * filled);
            turning[gas][ring] = if as_one_body > 0.0 {
                around / as_one_body
            } else {
                0.0
            };
        }
    }
    Ok(Run {
        times,
        turned,
        apart,
        density,
        turning,
        tally: cylinders.tally().clone(),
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

/// The two times that the equations of a slow rotation give a method at
/// a step, over the looks of a run: of the spin-up and of the separation.
fn times_by_the_equations(flow: &Flow, method: Method, zeta: f64, looks: &[f64]) -> [f64; 2] {
    let temperature = flow.wall_temperatures[1];
    let time_step = time_step_of(flow, zeta);
    // The kinematic viscosity: that of the gas as it is filled, whose
    // molecules have the mass one on average.
    let of_the_gas = temperature * viscosity(ARGON_FILLED);
    let by_the_step = viscosity_by_the_step(method, ARGON_FILLED, time_step);
    let slow = Slow {
        radius: flow.radii[1],
        wall_speed: flow.wall_speed,
        temperature,
        viscosity: |_| of_the_gas * by_the_step,
        diffusion: |argon: f64| {
            temperature
                * diffusion_coefficient()
                * coefficient_by_the_step(method, rate_of_the_drift(argon) * time_step)
        },
        slip: SLIP * of_the_gas * by_the_step * (0.5 * PI / temperature).sqrt(),
    };
    let turned = slow_rotation(&slow, looks);
    let in_the_end = apart_in_the_end_of_a_slow_rotation(flow.wall_speed, temperature);
    let momentum: Vec<f64> = turned.iter().map(|at| at.turned).collect();
    let apart: Vec<f64> = turned.iter().map(|at| at.apart / in_the_end).collect();
    [time_taken(looks, &momentum), time_taken(looks, &apart)]
}

pub fn run(request: &Request) -> Result<TestResult, String> {
    let flow = request.flow(settings())?;
    if flow.gas != Gas::MaxwellMolecules {
        return Err(
            "the gas of Test 12 is argon and helium as Maxwell molecules: no other can be asked for"
                .into(),
        );
    }
    if flow.radii[0] != 0.0 {
        return Err("the cylinder of Test 12 is filled to its axis: its inner radius is 0".into());
    }
    let seeds = flow.seeds();
    let temperature = flow.wall_temperatures[1];
    let radius = flow.radii[1];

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

    // The two times of each run of a case.
    let times_of = |runs: &[Run]| -> [Vec<f64>; 2] {
        [
            runs.iter()
                .map(|run| time_taken(&run.times, &run.turned))
                .collect(),
            runs.iter()
                .map(|run| time_taken(&run.times, &run.apart))
                .collect(),
        ]
    };
    let mean = |of: &[f64]| of.iter().sum::<f64>() / of.len() as f64;
    // The run at a very short step: the gas itself. Its two times, and
    // those that the equations give it.
    let mut errors_of_the_reference = [0.0; 2];
    let reference: Option<([f64; 2], [f64; 2])> =
        cases.iter().zip(&made).find_map(|(case, runs)| {
            let runs = runs.as_ref().ok().filter(|_| case.at_a_very_short_step)?;
            let [spin_up, separation] = times_of(runs);
            errors_of_the_reference = [
                Measured::of(&spin_up).error,
                Measured::of(&separation).error,
            ];
            Some((
                [mean(&spin_up), mean(&separation)],
                times_by_the_equations(&flow, case.method, case.zeta, &runs[0].times),
            ))
        });

    let exponents = exponents(flow.wall_speed, temperature);
    let (rings, shells_of_a_ring) = rings_of(&flow);
    let edges_of = |ring: usize| {
        (
            (ring * shells_of_a_ring) as f64 / flow.cells as f64,
            (((ring + 1) * shells_of_a_ring).min(flow.cells)) as f64 / flow.cells as f64,
        )
    };

    let mut curves = Vec::new();
    let mut refused = Vec::new();
    // For each method and splitting: the points of its two times along
    // the step, and what its steps counted.
    type AlongTheStep = (Method, Turns, [Vec<Point>; 2], Tally);
    let mut along_the_step: Vec<AlongTheStep> = Vec::new();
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
        let looks = &runs[0].times;

        // Along the run: against the equations of a slow rotation with
        // the viscosity and the diffusion coefficient of the gas.
        let of_the_gas = Slow {
            radius,
            wall_speed: flow.wall_speed,
            temperature,
            viscosity: |_| temperature * viscosity(ARGON_FILLED),
            diffusion: |_| temperature * diffusion_coefficient(),
            slip: SLIP * temperature * viscosity(ARGON_FILLED) * (0.5 * PI / temperature).sqrt(),
        };
        let by_the_equations = slow_rotation(&of_the_gas, looks);
        let in_the_end = apart_in_the_end_of_a_slow_rotation(flow.wall_speed, temperature);
        for (quantity, of_a_run, of_the_equations) in [
            (
                TURNED,
                (|run: &Run, look: usize| run.turned[look]) as fn(&Run, usize) -> f64,
                by_the_equations
                    .iter()
                    .map(|at| at.turned)
                    .collect::<Vec<f64>>(),
            ),
            (
                APART,
                |run: &Run, look: usize| run.apart[look],
                by_the_equations
                    .iter()
                    .map(|at| at.apart / in_the_end)
                    .collect(),
            ),
        ] {
            let points = (0..looks.len())
                .map(|look| {
                    let measured: Vec<f64> = runs.iter().map(|run| of_a_run(run, look)).collect();
                    let exact = of_the_equations[look];
                    let off: Vec<f64> = measured.iter().map(|value| value - exact).collect();
                    Point {
                        x: looks[look],
                        quantity: None,
                        measured: Measured::of(&measured),
                        exact,
                        predicted: None,
                        off: Measured::of(&off),
                        pairs_for_each_particle: None,
                    }
                })
                .collect();
            curves.push(curve(format!("{quantity}, {how}"), points));
        }

        // The gas at the end of the run, against the final state.
        for (gas, name) in ["argon", "helium"].into_iter().enumerate() {
            let points = (0..rings)
                .map(|ring| {
                    let (from, to) = edges_of(ring);
                    let exact = density_in_the_end_between(exponents[gas], from, to);
                    let measured: Vec<f64> =
                        runs.iter().map(|run| run.density[gas][ring]).collect();
                    let off: Vec<f64> = measured.iter().map(|value| value - exact).collect();
                    Point {
                        x: 0.5 * (from + to) * radius,
                        quantity: None,
                        measured: Measured::of(&measured),
                        exact,
                        predicted: Some(exact),
                        off: Measured::of(&off),
                        pairs_for_each_particle: None,
                    }
                })
                .collect();
            curves.push(curve(
                format!("{DENSITY_AT_THE_END}, of {name}, {how}"),
                points,
            ));
            let points = (0..rings)
                .map(|ring| {
                    let (from, to) = edges_of(ring);
                    let measured: Vec<f64> =
                        runs.iter().map(|run| run.turning[gas][ring]).collect();
                    let off: Vec<f64> = measured.iter().map(|value| value - 1.0).collect();
                    Point {
                        x: 0.5 * (from + to) * radius,
                        quantity: None,
                        measured: Measured::of(&measured),
                        exact: 1.0,
                        predicted: Some(1.0),
                        off: Measured::of(&off),
                        pairs_for_each_particle: None,
                    }
                })
                .collect();
            curves.push(curve(
                format!("{TURNING_AT_THE_END}, of {name}, {how}"),
                points,
            ));
        }

        // The two times.
        let measured = times_of(runs);
        let by_the_equations_of_the_gas = times_by_the_equations(&flow, Method::Bird, 1e-6, looks);
        let of_the_method = times_by_the_equations(&flow, case.method, case.zeta, looks);
        let points: [Point; 2] = [0, 1].map(|which| {
            let exact = by_the_equations_of_the_gas[which];
            let off: Vec<f64> = measured[which].iter().map(|time| time - exact).collect();
            Point {
                x: case.zeta,
                quantity: None,
                measured: Measured::of(&measured[which]),
                exact,
                predicted: match &reference {
                    Some((of_the_run, of_its_equations)) if !case.at_a_very_short_step => {
                        Some(of_the_run[which] * of_the_method[which] / of_its_equations[which])
                    }
                    _ => None,
                },
                off: Measured::of(&off),
                pairs_for_each_particle: None,
            }
        });
        if case.at_a_very_short_step {
            for (quantity, point) in [SPIN_UP, SEPARATION].into_iter().zip(points) {
                curves.push(Curve {
                    quantity: format!("{quantity}, {how}"),
                    method: case.method,
                    label: case.method.label(),
                    collision_fraction: None,
                    longest_step: case.method.longest_step(),
                    points: vec![point],
                    counted: counted.clone(),
                });
            }
        } else {
            let [spin_up, separation] = points;
            match along_the_step
                .iter_mut()
                .find(|(method, turns, ..)| *method == case.method && *turns == case.turns)
            {
                Some((_, _, of_both, of_all)) => {
                    of_both[0].push(spin_up);
                    of_both[1].push(separation);
                    of_all.add_tally(&tally);
                }
                None => along_the_step.push((
                    case.method,
                    case.turns,
                    [vec![spin_up], vec![separation]],
                    tally,
                )),
            }
        }
    }
    for (method, turns, of_both, tally) in along_the_step {
        for (quantity, points) in [SPIN_UP, SEPARATION].into_iter().zip(of_both) {
            curves.push(Curve {
                quantity: format!("{quantity}, {}", turns.name()),
                method,
                label: method.label(),
                collision_fraction: None,
                longest_step: method.longest_step(),
                points,
                counted: Counted::from(&tally),
            });
        }
    }
    if curves.is_empty() {
        return Err(match refused.first() {
            Some((_, _, why)) => format!("every run was refused: {why}"),
            None => "no method takes a step that is asked for".to_string(),
        });
    }

    // The lines: the final state.
    let radii: Vec<f64> = (0..=100).map(|part| part as f64 / 100.0).collect();
    let lines = ["argon", "helium"]
        .into_iter()
        .enumerate()
        .map(|(gas, name)| Line {
            name: format!("the final state, of {name}"),
            quantity: Some(DENSITY_AT_THE_END.to_string()),
            method: None,
            collision_fraction: None,
            y: radii
                .iter()
                .map(|&at| density_in_the_end(exponents[gas], at))
                .collect(),
            x: radii.iter().map(|at| at * radius).collect(),
        })
        .collect();

    let [alike_argon, unlike, alike_helium] = rates();
    let masses = masses();
    let of_the_wall = density_at_the_wall(flow.wall_speed, temperature);
    let slip = SLIP * temperature * viscosity(ARGON_FILLED) * (0.5 * PI / temperature).sqrt();
    let mut notes = vec![
        format!(
            "Argon and helium are the Maxwell molecules of Test 7: the masses {:.4} and {:.4}, \
             the collision rates {alike_argon:.4}, {unlike:.4} and {alike_helium:.4} of two \
             atoms of argon, of one of each and of two of helium. In equal parts the viscosity \
             is {:.4} and the diffusion coefficient {:.4}, at unit temperature and number \
             density.",
            masses[0],
            masses[1],
            viscosity(ARGON_FILLED),
            diffusion_coefficient(),
        ),
        format!(
            "The cylinder has the radius {radius} and its wall moves at {}. In the final state \
             argon is {:.2} times denser at the wall than at the axis and helium {:.3} times, \
             and the two together are {of_the_wall:.3} times as dense at the wall as they were \
             filled.",
            flow.wall_speed,
            exp(exponents[ARGON]),
            exp(exponents[HELIUM]),
        ),
        format!(
            "A step of the collision fraction ζ is ζ / {:.4} long: the collision fraction of a \
             cell is largest at the wall at the end of the run.",
            unlike * of_the_wall
        ),
        if exp(exponents[ARGON]) > FAST {
            format!(
                "This is a fast rotation: the argon ends in a layer at the wall, denser by e in \
                 every {:.2} of the radius, where the shells are {:.3} wide. The final state is \
                 exact at any speed. The equations of a slow rotation do not hold here: they \
                 leave out that the gas is pressed to the wall and heated while it is sheared. \
                 Their two times are shown for what they are, and what a method is to give for \
                 its two times is a rough guide and no more.",
                0.5 * radius / exponents[ARGON],
                radius / flow.cells as f64,
            )
        } else {
            format!(
                "The equations of a slow rotation are solved with a slip length of {slip:.3} at \
                 the wall, that of one gas of the viscosity of the mixture. They leave out that \
                 the gas is pressed to the wall and heated while it is sheared, and give the two \
                 times to within a tenth or two."
            )
        },
        if reference.is_some() {
            format!(
                "What a method is to give is the time of the run at a very short step, longer or \
                 shorter by as much as the equations make it with the viscosity and the \
                 diffusion coefficient of the step of the method. That run has its own scatter, \
                 and what a method is to give is known no better: to {:.2} in the time of the \
                 spin-up and to {:.1} in the time of the separation.",
                errors_of_the_reference[0], errors_of_the_reference[1]
            )
        } else {
            "There is no run at a very short step, and so nothing that a method is to give for \
             the two times."
                .to_string()
        },
        format!(
            "The gas at the end of the run is the mean over the last {AT_THE_END} of the run, \
             in rings {:.1} wide.",
            shells_of_a_ring as f64 * radius / flow.cells as f64
        ),
    ];
    notes.extend(notes_on_what_is_left_out(&flow.left_out(), &refused));

    let mut result = TestResult {
        test: 12,
        title: TITLE.to_string(),
        gas: GAS.to_string(),
        version: env!("CARGO_PKG_VERSION").to_string(),
        x: "the time along the run, the radius for the gas at the end, and the collision \
            fraction for the two times"
            .to_string(),
        particles: flow.particles,
        seeds,
        parameters: BTreeMap::from([
            ("radius".to_string(), radius),
            ("cells".to_string(), flow.cells as f64),
            (
                "particles_of_a_cell".to_string(),
                flow.particles_of_a_cell(),
            ),
            ("time".to_string(), flow.time),
            ("wall_speed".to_string(), flow.wall_speed),
            ("wall_temperature".to_string(), temperature),
            ("short_step".to_string(), flow.short_step),
            ("mass_of_argon".to_string(), masses[0]),
            ("mass_of_helium".to_string(), masses[1]),
            ("viscosity".to_string(), viscosity(ARGON_FILLED)),
            ("diffusion_coefficient".to_string(), diffusion_coefficient()),
            ("slip".to_string(), slip),
            ("exponent_of_argon".to_string(), exponents[ARGON]),
            ("exponent_of_helium".to_string(), exponents[HELIUM]),
            ("density_at_the_wall_in_the_end".to_string(), of_the_wall),
            (
                "apart_in_the_end".to_string(),
                mean_square_radius(exponents[ARGON]) - mean_square_radius(exponents[HELIUM]),
            ),
            (
                "time_step_of_unit_collision_fraction".to_string(),
                time_step_of(&flow, 1.0),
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

    fn close(a: f64, b: f64, within: f64) -> bool {
        (a - b).abs() <= within
    }

    #[test]
    fn the_final_state_is_the_law_of_a_centrifuge() {
        for exponent in [1e-9, 0.09, 0.9, 12.0] {
            // The density is one on average over the cylinder, and its
            // mean square radius is the closed form.
            let places = 20_000;
            let (mut all, mut square) = (0.0, 0.0);
            for place in 0..places {
                let x = (place as f64 + 0.5) / places as f64;
                let density = density_in_the_end(exponent, x.sqrt());
                all += density / places as f64;
                square += density * x / places as f64;
            }
            assert!(close(all, 1.0, 1e-6), "{exponent}: {all}");
            assert!(close(square, mean_square_radius(exponent), 1e-6));
            assert!(close(
                density_in_the_end_between(exponent, 0.0, 1.0),
                1.0,
                1e-12
            ));
            assert!(close(
                density_in_the_end_between(exponent, 0.6, 0.600001),
                density_in_the_end(exponent, 0.6),
                1e-4
            ));
        }
        // The cylinder of the article: argon 160 000 times denser at the
        // wall than at the axis.
        let [of_argon, of_helium] = exponents(3.635, 1.0);
        assert!(close(of_argon, 12.0, 0.05) && close(of_helium, 1.2, 0.01));
        assert!(close(exp(of_argon) / 1.6e5, 1.0, 0.05));
    }

    #[test]
    fn a_slow_rotation_ends_as_one_body_with_the_gases_apart() {
        let slow = Slow {
            radius: 30.0,
            wall_speed: 0.4,
            temperature: 1.0,
            viscosity: |_| 2.0,
            diffusion: |_| 5.0,
            slip: 3.0,
        };
        let times = [0.0, 20.0, 60.0, 2000.0];
        let turned = slow_rotation(&slow, &times);
        assert_eq!(
            turned[0],
            Turned {
                turned: 0.0,
                apart: 0.0
            }
        );
        assert!(turned[1].turned > 0.1 && turned[1].turned < 0.6);
        assert!(turned[2].turned > turned[1].turned);
        assert!(turned[2].apart > turned[1].apart && turned[1].apart > 0.0);
        // In the end: one body, and the gases apart as the balance of
        // the turning and the diffusion has them.
        assert!(close(turned[3].turned, 1.0, 1e-6));
        let in_the_end = apart_in_the_end_of_a_slow_rotation(0.4, 1.0);
        assert!(close(turned[3].apart, in_the_end, 2e-4 * in_the_end));
        // For a slow rotation that is the final state itself.
        let [of_argon, of_helium] = exponents(0.4, 1.0);
        let exact = mean_square_radius(of_argon) - mean_square_radius(of_helium);
        assert!(
            close(in_the_end, exact, 0.02 * exact),
            "{in_the_end} {exact}"
        );

        // Without slip the slowest part of the spin-up decays at the rate
        // ν j² / R², with j = 3.8317 the first zero of the Bessel function
        // J₁: late in the spin-up, what is lacking falls by that rate.
        let sticking = Slow { slip: 0.0, ..slow };
        let late = slow_rotation(&sticking, &[150.0, 200.0]);
        let rate = ((1.0 - late[0].turned) / (1.0 - late[1].turned)).ln() / 50.0;
        let j = 3.831_705_970_207_512_f64;
        assert!(close(rate, 2.0 * j * j / 900.0, 2e-3 * rate), "{rate}");
        // A gas of twice the viscosity and the diffusion does the same in
        // half the time.
        let faster = Slow {
            radius: 30.0,
            wall_speed: 0.4,
            temperature: 1.0,
            viscosity: |_| 4.0,
            diffusion: |_| 10.0,
            slip: 3.0,
        };
        let sooner = slow_rotation(&faster, &[10.0, 30.0]);
        assert!(close(sooner[0].turned, turned[1].turned, 1e-3));
        assert!(close(
            sooner[1].apart,
            turned[2].apart,
            1e-3 * turned[2].apart
        ));
    }

    #[test]
    fn the_time_taken_is_the_time_constant_of_an_exponential() {
        let times: Vec<f64> = (0..=4000).map(|step| step as f64 * 0.01).collect();
        let approach: Vec<f64> = times.iter().map(|time| 1.0 - exp(-time / 3.0)).collect();
        assert!(close(time_taken(&times, &approach), 3.0, 1e-4));
    }
}
