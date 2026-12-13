//! Test 9: the torque between two cylinders.
//!
//! Two cylinders, one inside the other, with gas in the gap. The inner one
//! turns steadily and the outer one is still, and both are at the
//! temperature of the gas. The gas is the same at every height and at
//! every angle: this is the flow below the speed at which vortices form
//! (Test 11). Measured: the torque that the gas passes to the outer
//! cylinder, at several speeds of the inner one.
//!
//! Against: the torque that the viscosity of Test 5 predicts, and the same
//! flow at a step so short that the method no longer matters, made with
//! Bird's scheme.
//!
//! # The cylinders
//!
//! They are those of Kuhlthau's experiment, [`kuhlthau`]: an outer radius
//! of 6.35 cm, an inner one of 5.08 or 5.73 cm, and air at 13.3 Pa in the
//! gap, which is 32 or 16 mean free paths wide. The inner cylinder made
//! 400 to 1400 turns a second, which is 0.44 to 1.54 thermal speeds at its
//! surface. The test as it stands has the wider gap.
//!
//! # How the torque is taken from a run
//!
//! A particle in free flight keeps its angular momentum about the axis,
//! and in a steady flow as much of it crosses every surface between the
//! cylinders in a unit of time: the torque. It is counted at every
//! surface between two shells over the whole run, and the mean of them
//! is taken. It is given over
//!
//! ```text
//! G₀ = 4π μ U R₁ R₂² / (R₂² - R₁²),
//! ```
//!
//! the torque on a unit of height that a slow flow of a gas of the
//! viscosity `μ` has when the gas sticks to the walls, with `U` the speed
//! of the surface of the inner cylinder.
//!
//! # What the viscosity predicts
//!
//! The gas slips at the walls, as it does in Test 5, by the length `ℓ`
//! that was measured there. Between the walls the angular momentum that
//! crosses a surface is `-2π μ r³ d(u/r)/dr`, and with the slip at both
//! walls the torque of a slow flow comes to
//!
//! ```text
//! G / G₀ = 1 / (1 + 2 ℓ K),    K = (R₁³ + R₂³) / (R₁ R₂ (R₂² - R₁²)).
//! ```
//!
//! The flow is not slow. At the speeds of the experiment the shear heats
//! the gas by up to a tenth of its temperature, which makes it more
//! viscous, and the gas is thrown outwards. So the prediction is the
//! steady flow of a gas with the viscosity of Test 5 and the heat
//! conduction of Test 6, both rising with the temperature, that slips at
//! the walls by the length of Test 5 and whose temperature jumps there by
//! the length of Test 6: [`flow_between_cylinders`]. With `ω = u/r`, `g`
//! the torque over `2π` and `C` the energy that crosses a surface over
//! `2π`, both the same at every radius,
//!
//! ```text
//! dω/dr = -g / (μ(T) r³),    dT/dr = (g ω - C) / (κ(T) r),    dp/dr = n ω² r,
//! ```
//!
//! with `p = nT`, and at each wall the gas misses the velocity and the
//! temperature of the wall by the slip length and the jump length of the
//! gas there times its rate of shear and its gradient of temperature.
//!
//! A method at a step has the viscosity and the heat conduction of the
//! gas times a factor each, [`coefficient_by_the_step`], and a slip and a
//! jump longer or shorter by as much. What a method is to give is set
//! from the run at a very short step, at the same speed, times what the
//! prediction changes by from the coefficients of that run to those of
//! the method: what is left of the layers at the walls, which the
//! equations do not have, is the same in both to the first order.

use std::collections::BTreeMap;
use std::f64::consts::PI;

use hdsmc::Tally;
use hdsmc::cylinders::{Cylinder, Cylinders, Ends, Refused, Shape, Shells, Walls};
use hdsmc::math::pow;
use hdsmc::random::Rng;

use crate::flow::{
    DENSITY, Gas, MEAN_FREE_PATH, coefficient_by_the_step, notes_on_what_is_left_out,
    runs_of_every_case,
};
use crate::method::{InCells, Kept, Method};
use crate::request::{
    Flow, Request, methods_of_every_comparison, steps_of_every_comparison, stream, stream_of,
};
use crate::result::{Counted, Curve, Line, Measured, Point, TestResult, evenly};
use crate::test_5::{Case, cases_of};
use crate::test_6::jump_of;
use crate::test_10::slip_of;

pub const TITLE: &str = "The torque between two cylinders";
pub const GAS: &str = "variable hard spheres";

const OF_THE_TORQUE: &str = "the torque on the outer cylinder, over that of a slow flow of a gas that sticks to the \
     walls";

/// Kuhlthau's cylinders and the air between them, in the units of the
/// tests (A.R. Kuhlthau, "Recent low density experiments using rotating
/// cylinder techniques", Proc. First Int. Symp. on Rarefied Gas Dynamics,
/// 1960).
///
/// The temperature of the experiment is not in the article and is taken
/// as 293 K. Air is the variable hard spheres of Bird (1994, Tables A1 and
/// A2): a molecule of 4.81 × 10⁻²⁶ kg and of the diameter 4.19 × 10⁻¹⁰ m at
/// 273 K, with the exponent 0.77.
pub mod kuhlthau {
    use std::f64::consts::PI;

    use crate::flow::{EXPONENT_OF_AIR, MEAN_FREE_PATH};

    /// The pressure of the air at rest, in pascals.
    pub const PRESSURE: f64 = 13.3;
    /// The temperature, in kelvins.
    pub const TEMPERATURE: f64 = 293.0;
    /// The radius of the outer cylinder, in metres.
    pub const OUTER_RADIUS: f64 = 0.0635;
    /// The radii of the two inner cylinders, in metres.
    pub const INNER_RADII: [f64; 2] = [0.0508, 0.0573];
    /// The length of the cylinders, in metres.
    pub const LENGTH: f64 = 0.0381;
    /// The turns that the inner cylinder made in a second, from and to.
    pub const TURNS_A_SECOND: [f64; 2] = [400.0, 1400.0];

    const BOLTZMANN: f64 = 1.380_649e-23;
    const MASS_OF_A_MOLECULE: f64 = 4.81e-26;
    const DIAMETER: f64 = 4.19e-10;
    const TEMPERATURE_OF_THE_DIAMETER: f64 = 273.0;

    /// The number of molecules in a cubic metre.
    pub fn number_density() -> f64 {
        PRESSURE / (BOLTZMANN * TEMPERATURE)
    }

    /// The mean free path of the air, in metres:
    /// `1 / (√2 π d² n (T_ref / T)^(ω - 1/2))`.
    pub fn mean_free_path() -> f64 {
        let warmer = (TEMPERATURE_OF_THE_DIAMETER / TEMPERATURE).powf(EXPONENT_OF_AIR - 0.5);
        1.0 / (2.0_f64.sqrt() * PI * DIAMETER * DIAMETER * number_density() * warmer)
    }

    /// The unit of length of the tests, in metres: their mean free path is
    /// `√(8/π)` of it.
    pub fn unit_of_length() -> f64 {
        mean_free_path() / MEAN_FREE_PATH
    }

    /// The thermal speed `√(kT/m)`, in metres a second.
    pub fn thermal_speed() -> f64 {
        (BOLTZMANN * TEMPERATURE / MASS_OF_A_MOLECULE).sqrt()
    }

    /// The radii of the inner and the outer cylinder in the units of the
    /// tests, with the wider gap or the narrower.
    pub fn radii(narrower: bool) -> [f64; 2] {
        let inner = INNER_RADII[usize::from(narrower)];
        [inner / unit_of_length(), OUTER_RADIUS / unit_of_length()]
    }

    /// The speed of the surface of an inner cylinder of the given radius,
    /// in the units of the tests, in thermal speeds, at so many turns a
    /// second.
    pub fn speed(inner_radius: f64, turns_a_second: f64) -> f64 {
        2.0 * PI * inner_radius * unit_of_length() * turns_a_second / thermal_speed()
    }

    /// The torque on the whole length of the cylinders, in newton metres,
    /// for a torque of one on a unit of height in the units of the tests.
    pub fn newton_metres() -> f64 {
        let density = number_density() * MASS_OF_A_MOLECULE;
        let speed = thermal_speed();
        density * speed * speed * unit_of_length() * unit_of_length() * LENGTH
    }
}

/// What the test runs with, unless the request says otherwise: sized for
/// the runs that the article shows, which take an hour on a laptop. The
/// speeds are those of 400, 800, 1100 and 1400 turns a second. The
/// shells are 0.16 mean free paths wide: shells half a mean free path
/// wide pass 2% more torque.
pub fn settings() -> Flow {
    let radii = kuhlthau::radii(false);
    Flow {
        particles: 100_000,
        runs: 8,
        seed: 1,
        collision_fractions: steps_of_every_comparison(),
        methods: methods_of_every_comparison(),
        time: 1_600.0,
        settle: 400.0,
        cells: 200,
        length: 40.0,
        gas: Gas::VariableHardSpheres,
        wall_speed: 0.6,
        wall_temperatures: [1.0, 1.0],
        turns: vec![crate::flow::Turns::InTurn],
        short_step: 0.05,
        beam_share: 0.1,
        beam_speed: 4.0,
        wave_runs: 0,
        wave_length: 100.0,
        radii,
        wall_speeds: [400.0, 800.0, 1100.0, 1400.0]
            .map(|turns| (1e4 * kuhlthau::speed(radii[0], turns)).round() / 1e4)
            .to_vec(),
        height: 1.0,
        layers: 1,
    }
}

fn refused(refused: Refused) -> String {
    refused.to_string()
}

/// `K` of the form of the torque: `(R₁³ + R₂³) / (R₁ R₂ (R₂² - R₁²))`.
pub(crate) fn of_the_slip(radii: [f64; 2]) -> f64 {
    let [inner, outer] = radii;
    (inner.powi(3) + outer.powi(3)) / (inner * outer * (outer * outer - inner * inner))
}

/// The torque of a slow flow of a gas that slips at the walls by the
/// length `slip`, over that of one that sticks: `1 / (1 + 2 ℓ K)`.
pub fn torque_with_slip(radii: [f64; 2], slip: f64) -> f64 {
    1.0 / (1.0 + 2.0 * slip * of_the_slip(radii))
}

/// The velocity around the axis of that flow at the radius `r`, over the
/// speed of the surface of the inner cylinder: `a / r + b r`, with the
/// gas slower than the inner wall and faster than the outer one by the
/// slip length times its rate of shear there.
pub fn velocity_with_slip(radii: [f64; 2], slip: f64, r: f64) -> f64 {
    let [inner, outer] = radii;
    // `a` is half the torque over 2π μ U.
    let a = torque_with_slip(radii, slip) * inner * outer * outer / (outer * outer - inner * inner);
    let b = -a * (1.0 / (outer * outer) - 2.0 * slip / outer.powi(3));
    a / r + b * r
}

/// A gas as the equations of a flow have it: its coefficients at unit
/// temperature and number density.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Fluid {
    pub viscosity: f64,
    pub conduction: f64,
    /// The power of the temperature with which both rise.
    pub exponent: f64,
    /// The slip length and the jump length at a wall.
    pub slip: f64,
    pub jump: f64,
}

impl Fluid {
    /// A gas of the tests, with the slip and the jump that were measured
    /// in Tests 5 and 6.
    pub fn of(gas: Gas) -> Self {
        Self {
            viscosity: gas.viscosity(),
            conduction: gas.conduction(),
            exponent: gas.exponent(),
            slip: slip_of(gas),
            jump: jump_of(gas),
        }
    }

    /// The gas as a method has it at a step: its viscosity and its heat
    /// conduction times a factor each, and the slip and the jump with
    /// them.
    pub fn by_the_step(self, of_the_viscosity: f64, of_the_conduction: f64) -> Self {
        Self {
            viscosity: self.viscosity * of_the_viscosity,
            conduction: self.conduction * of_the_conduction,
            slip: self.slip * of_the_viscosity,
            jump: self.jump * of_the_conduction,
            ..self
        }
    }
}

/// The steady flow between two cylinders that the equations of a viscous
/// gas give.
#[derive(Debug, Clone, PartialEq)]
pub struct Between {
    /// The torque on a unit of height of the outer cylinder.
    pub torque: f64,
    /// The heat that a unit of height of the outer cylinder is given in a
    /// unit of time.
    pub heat_to_the_outer_cylinder: f64,
    /// The velocity around the axis, the temperature and the number
    /// density of the gas in the middle of each shell.
    pub velocity: Vec<f64>,
    pub temperature: Vec<f64>,
    pub density: Vec<f64>,
}

/// The flow of `fluid` between an inner cylinder whose surface has the
/// speed `speed` and an outer one at rest, with the temperatures `walls`,
/// and a mean number density of one: the equations at the head of this
/// file, in `shells` shells of equal width.
///
/// The three numbers that are not known at the inner cylinder, the
/// torque, the energy that crosses and the pressure there, are found by
/// Newton's method from what is asked at the outer one.
pub fn flow_between_cylinders(
    fluid: Fluid,
    radii: [f64; 2],
    speed: f64,
    walls: [f64; 2],
    shells: usize,
) -> Between {
    let [inner, outer] = radii;
    // Two steps of the integration to a shell: its middle is a point.
    let steps = 2 * shells;
    let h = (outer - inner) / steps as f64;
    let half_of_the_area = 0.5 * (outer * outer - inner * inner);
    let mu = |t: f64| fluid.viscosity * pow(t, fluid.exponent);
    let kappa = |t: f64| fluid.conduction * pow(t, fluid.exponent);
    // The mean free path of the gas goes as `T^(ω+1/2) / p`, and the slip
    // and the jump with it: over the viscosity or the heat conduction,
    // that leaves `√T / p` over the coefficient at unit temperature.
    let slip = |t: f64, p: f64| fluid.slip * t.sqrt() / (p * fluid.viscosity);
    let jump = |t: f64, p: f64| fluid.jump * t.sqrt() / (p * fluid.conduction);

    // From the inner cylinder to the outer: `[ω, T, p, ∫ n r dr]` at every
    // point, for a speed of the inner cylinder, a torque `g`, an energy
    // `c` and a pressure `p` there.
    let integrate = |speed: f64, [g, c, p]: [f64; 3]| -> Vec<[f64; 4]> {
        // The gas at the inner wall, by the slip and the jump there.
        let mut t = walls[0];
        let mut w = speed / inner;
        for _ in 0..60 {
            w = speed / inner - slip(t, p) * g / inner.powi(3);
            t = walls[0] + jump(t, p) * (g * w - c) / inner;
        }
        let rates = |r: f64, y: [f64; 4]| -> [f64; 4] {
            let [w, t, p, _] = y;
            [
                -g / (mu(t) * r * r * r),
                (g * w - c) / (kappa(t) * r),
                p / t * w * w * r,
                p / t * r,
            ]
        };
        let mut points = Vec::with_capacity(steps + 1);
        let mut y = [w, t, p, 0.0];
        points.push(y);
        for step in 0..steps {
            let r = inner + step as f64 * h;
            let add = |y: [f64; 4], k: [f64; 4], by: f64| {
                [
                    y[0] + by * k[0],
                    y[1] + by * k[1],
                    y[2] + by * k[2],
                    y[3] + by * k[3],
                ]
            };
            let k1 = rates(r, y);
            let k2 = rates(r + 0.5 * h, add(y, k1, 0.5 * h));
            let k3 = rates(r + 0.5 * h, add(y, k2, 0.5 * h));
            let k4 = rates(r + h, add(y, k3, h));
            for i in 0..4 {
                y[i] += h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
            }
            points.push(y);
        }
        points
    };
    // What is asked at the outer cylinder: the slip, the jump, and all of
    // the gas between the two.
    let missed = |speed: f64, unknown: [f64; 3]| -> [f64; 3] {
        let [g, c, _] = unknown;
        let [w, t, p, gas] = integrate(speed, unknown)[steps];
        [
            w * outer - slip(t, p) * g / (outer * outer),
            t - walls[1] + jump(t, p) * (g * w - c) / outer,
            gas - half_of_the_area,
        ]
    };

    // From a slow flow, with half of the work of the inner cylinder
    // leaving at each wall, to the speed that is asked for in stages of
    // no more than a quarter of a thermal speed: each stage starts from
    // the flow of the one before.
    let stages = ((speed / 0.25).ceil() as usize).max(1);
    let slow = 2.0 * fluid.viscosity * inner * outer * outer / (outer * outer - inner * inner)
        * torque_with_slip(radii, fluid.slip);
    let first = speed / stages as f64;
    let mut unknown = [slow * first, 0.5 * slow * first * first / inner, walls[0]];
    for stage in 1..=stages {
        let speed = speed * stage as f64 / stages as f64;
        if stage > 1 {
            // The torque goes as the speed and the energy as its square.
            let faster = stage as f64 / (stage - 1) as f64;
            unknown[0] *= faster;
            unknown[1] *= faster * faster;
        }
        for _ in 0..40 {
            let now = missed(speed, unknown);
            // The matrix of how each miss changes with each unknown.
            let mut matrix = [[0.0; 3]; 3];
            for column in 0..3 {
                let mut moved = unknown;
                let by = 1e-6 * unknown[column].abs().max(1e-6);
                moved[column] += by;
                let then = missed(speed, moved);
                for row in 0..3 {
                    matrix[row][column] = (then[row] - now[row]) / by;
                }
            }
            let change = solve(matrix, now);
            for i in 0..3 {
                unknown[i] -= change[i];
            }
            let small = (0..3).all(|i| change[i].abs() <= 1e-13 * unknown[i].abs().max(1e-3));
            if small {
                break;
            }
        }
    }

    let points = integrate(speed, unknown);
    let middle = |shell: usize| points[2 * shell + 1];
    let radius = |shell: usize| inner + (2 * shell + 1) as f64 * h;
    let [g, c, _] = unknown;
    Between {
        torque: 2.0 * PI * g,
        heat_to_the_outer_cylinder: 2.0 * PI * (c - g * points[steps][0]),
        velocity: (0..shells)
            .map(|shell| middle(shell)[0] * radius(shell))
            .collect(),
        temperature: (0..shells).map(|shell| middle(shell)[1]).collect(),
        density: (0..shells)
            .map(|shell| middle(shell)[2] / middle(shell)[1])
            .collect(),
    }
}

/// Fills the gap between the cylinders with `particles` particles of the
/// gas that the equations give, `near`: as dense, as fast around the
/// axis and as hot in each shell as it is there, and the same at every
/// height. The steady flow of the particles is near it.
pub(crate) fn fill_as_the_equations_give<M: Default + Clone>(
    cylinders: &mut Cylinders<M>,
    particles: usize,
    near: &Between,
    rng: &mut Rng,
) {
    let shape = *cylinders.shape();
    let shells = near.density.len();
    let width = (shape.outer_radius - shape.inner_radius) / shells as f64;
    let from = |shell: usize| shape.inner_radius + shell as f64 * width;
    // The share of the gas that is inside the outer edge of each shell.
    let mut inside = Vec::with_capacity(shells);
    let mut gas = 0.0;
    for (shell, density) in near.density.iter().enumerate() {
        gas += density * (from(shell + 1).powi(2) - from(shell).powi(2));
        inside.push(gas);
    }
    for _ in 0..particles {
        let drawn = gas * rng.uniform();
        let shell = inside
            .partition_point(|&inside| inside <= drawn)
            .min(shells - 1);
        // Evenly over the volume of the shell: the square of the radius
        // is even.
        let (inner, outer) = (from(shell), from(shell + 1));
        let radius = (inner * inner + (outer * outer - inner * inner) * rng.uniform())
            .sqrt()
            .clamp(shape.inner_radius, shape.outer_radius);
        let height = shape.height * rng.uniform();
        let spread = near.temperature[shell].sqrt();
        let velocity = [
            spread * rng.normal(),
            near.velocity[shell] + spread * rng.normal(),
            spread * rng.normal(),
        ];
        cylinders.add(radius, height, velocity);
    }
}

/// The solution of three equations in three unknowns, by elimination.
fn solve(mut matrix: [[f64; 3]; 3], mut right: [f64; 3]) -> [f64; 3] {
    for column in 0..3 {
        let pivot = (column..3)
            .max_by(|&a, &b| matrix[a][column].abs().total_cmp(&matrix[b][column].abs()))
            .unwrap_or(column);
        matrix.swap(column, pivot);
        right.swap(column, pivot);
        for row in column + 1..3 {
            let by = matrix[row][column] / matrix[column][column];
            for k in column..3 {
                matrix[row][k] -= by * matrix[column][k];
            }
            right[row] -= by * right[column];
        }
    }
    let mut solution = [0.0; 3];
    for row in (0..3).rev() {
        let known: f64 = (row + 1..3).map(|k| matrix[row][k] * solution[k]).sum();
        solution[row] = (right[row] - known) / matrix[row][row];
    }
    solution
}

/// How much hotter than its walls the gas between the cylinders can get,
/// with the inner one at the speed `speed`: the bound of the collision
/// rate is set for a gas this hot. The shear heats the gas by some
/// `U²/20` of the temperature of the walls.
fn heated(speed: f64) -> f64 {
    1.1 + speed * speed / 12.0
}

/// What one run measured.
struct Spun {
    /// The torque on a unit of height of the outer cylinder, over `G₀`.
    torque: f64,
    /// The velocity around the axis, the temperature and the number
    /// density of each shell.
    velocity: Vec<f64>,
    temperature: Vec<f64>,
    density: Vec<f64>,
    tally: Tally,
}

fn spun(flow: &Flow, speed: f64, place: usize, case: &Case, seed: u64) -> Result<Spun, String> {
    let hottest = heated(speed) * flow.wall_temperatures[0].max(flow.wall_temperatures[1]);
    let gas = flow.gas.model(hottest);
    let time_step = gas.time_step(case.zeta);
    let shape = Shape {
        inner_radius: flow.radii[0],
        outer_radius: flow.radii[1],
        height: flow.height,
        shells: flow.cells,
        layers: 1,
        spacing: Shells::EqualWidth,
    };
    let walls = Walls {
        inner: Cylinder::turning(flow.wall_temperatures[0], speed),
        outer: Cylinder::at_rest(flow.wall_temperatures[1]),
        ends: Ends::Periodic,
    };
    let [inner, outer] = flow.radii;
    let volume = PI * (outer * outer - inner * inner) * flow.height;
    let per_particle = volume / flow.particles as f64;
    let mut cylinders: Cylinders<Kept> =
        Cylinders::new(shape, walls, per_particle).with_density(DENSITY);
    // The gas starts as the equations of a viscous gas give it.
    let near = flow_between_cylinders(
        Fluid::of(flow.gas),
        flow.radii,
        speed,
        flow.wall_temperatures,
        flow.cells,
    );
    fill_as_the_equations_give(
        &mut cylinders,
        flow.particles,
        &near,
        &mut stream(seed, &[10 + place as u64]),
    );

    let mut scheme = InCells::new(case.method, case.zeta);
    let mut rng = stream_of(seed, case.method, case.zeta, 10 + place as u64);
    let splitting = flow.turns[0].splitting();
    for _ in 0..(flow.settle / time_step).ceil() as usize {
        cylinders
            .advance(&mut scheme, &gas, time_step, splitting, &mut rng)
            .map_err(refused)?;
    }
    cylinders.clear_counts();
    let mut profile = cylinders.profile();
    let steps = ((flow.time / time_step).round() as usize).max(1);
    // The gas is looked at twice in a mean collision time.
    let every = ((0.5 / time_step).round() as usize).max(1);
    for step in 0..steps {
        cylinders
            .advance(&mut scheme, &gas, time_step, splitting, &mut rng)
            .map_err(refused)?;
        if step % every == 0 {
            cylinders.sample(&mut profile);
        }
    }
    let elapsed = steps as f64 * time_step;

    // The angular momentum that crossed a surface outwards: the same at
    // every surface of a steady flow, so the mean of all of them.
    let faces = 1..flow.cells;
    let torque = faces
        .clone()
        .map(|face| cylinders.crossed(face).angular_momentum)
        .sum::<f64>()
        / faces.len() as f64
        * per_particle
        / (elapsed * flow.height);
    Ok(Spun {
        torque: torque / (speed * torque_of_a_slow_flow(flow.gas, flow.radii)),
        velocity: (0..flow.cells)
            .map(|cell| profile.velocity(cell)[1])
            .collect(),
        temperature: (0..flow.cells)
            .map(|cell| profile.temperature(cell))
            .collect(),
        density: (0..flow.cells)
            .map(|cell| profile.number_density(cell))
            .collect(),
        tally: cylinders.tally().clone(),
    })
}

/// `G₀` for a unit of the speed of the inner cylinder.
pub fn torque_of_a_slow_flow(gas: Gas, radii: [f64; 2]) -> f64 {
    let [inner, outer] = radii;
    4.0 * PI * gas.viscosity() * inner * outer * outer / (outer * outer - inner * inner)
}

pub fn run(request: &Request) -> Result<TestResult, String> {
    run_with(request, settings())
}

/// The test with other settings where the request leaves them out: a
/// test beyond the article makes the same runs with other methods and at
/// other steps (Tests 16 and 17).
pub(crate) fn run_with(request: &Request, given: Flow) -> Result<TestResult, String> {
    let flow = request.flow(given)?;
    if flow.radii[0] <= 0.0 {
        return Err("the test needs an inner cylinder".to_string());
    }
    if flow.wall_speeds.contains(&0.0) {
        return Err("a speed of the inner cylinder must be above 0".to_string());
    }
    let cases = cases_of(&flow);
    let speeds = flow.wall_speeds.clone();
    let seeds = flow.seeds();
    let gas = flow.gas;
    let fluid = Fluid::of(gas);
    let slow = torque_of_a_slow_flow(gas, flow.radii);
    // The torque that the equations give for a gas, over `G₀`.
    let torque_of = |fluid: Fluid, speed: f64| {
        flow_between_cylinders(fluid, flow.radii, speed, flow.wall_temperatures, flow.cells).torque
            / (speed * slow)
    };
    // The gas as a method has it at a step.
    let by_the_step = |method: Method, zeta: f64, speed: f64| {
        let hottest = heated(speed) * flow.wall_temperatures[0].max(flow.wall_temperatures[1]);
        let step = gas.model(hottest).time_step(zeta);
        fluid.by_the_step(
            coefficient_by_the_step(method, step / gas.time_of_the_stress()),
            coefficient_by_the_step(method, step / gas.time_of_the_heat_flux()),
        )
    };

    // Every case at every speed: the job `speed × cases + case`.
    let made = runs_of_every_case(speeds.len() * cases.len(), &seeds, |job, seed| {
        let (place, case) = (job / cases.len(), job % cases.len());
        spun(&flow, speeds[place], place, &cases[case], seed)
    });
    let at = |place: usize, case: usize| &made[place * cases.len() + case];

    // The run at a very short step, speed by speed: the mean of its runs.
    let short = cases.iter().position(|case| case.at_a_very_short_step);
    let of_the_short_step = |place: usize| -> Option<f64> {
        let runs = at(place, short?).as_ref().ok()?;
        Some(runs.iter().map(|run| run.torque).sum::<f64>() / runs.len() as f64)
    };

    let exact: Vec<f64> = speeds
        .iter()
        .map(|&speed| torque_of(fluid, speed))
        .collect();
    let mut left_out = Vec::new();
    let mut curves = Vec::new();
    let mut shown: Option<(usize, &Vec<Spun>)> = None;
    for (index, case) in cases.iter().enumerate() {
        let mut points = Vec::new();
        let mut tally = Tally::new();
        for (place, &speed) in speeds.iter().enumerate() {
            let runs = match at(place, index) {
                Ok(runs) => runs,
                Err(why) => {
                    left_out.push((
                        case.method,
                        case.zeta,
                        format!("at the speed {speed}: {why}"),
                    ));
                    continue;
                }
            };
            runs.iter().for_each(|run| tally.add_tally(&run.tally));
            // The flow that is shown: the fastest of the very short step,
            // or of the first case if there is no such run.
            if case.at_a_very_short_step || short.is_none() && index == 0 {
                shown = Some((place, runs));
            }
            let torques: Vec<f64> = runs.iter().map(|run| run.torque).collect();
            let off: Vec<f64> = torques.iter().map(|torque| torque - exact[place]).collect();
            let of_the_step = torque_of(by_the_step(case.method, case.zeta, speed), speed);
            let predicted = match (case.at_a_very_short_step, short) {
                (false, Some(short)) => of_the_short_step(place).map(|measured| {
                    let of_the_short_step = torque_of(
                        by_the_step(cases[short].method, cases[short].zeta, speed),
                        speed,
                    );
                    measured * of_the_step / of_the_short_step
                }),
                _ => Some(of_the_step),
            };
            points.push(Point {
                x: speed,
                quantity: None,
                measured: Measured::of(&torques),
                exact: exact[place],
                predicted,
                off: Measured::of(&off),
                pairs_for_each_particle: None,
            });
        }
        if points.is_empty() {
            continue;
        }
        curves.push(Curve {
            quantity: if case.at_a_very_short_step {
                format!("{OF_THE_TORQUE}, at a very short step")
            } else {
                OF_THE_TORQUE.to_string()
            },
            method: case.method,
            label: case.method.label(),
            collision_fraction: Some(case.zeta),
            longest_step: case.method.longest_step(),
            points,
            counted: Counted::from(&tally),
        });
    }
    let Some((shown_at, shown)) = shown else {
        return Err(match left_out.first() {
            Some((_, _, why)) => format!("every run was refused: {why}"),
            None => "no method takes a step that is asked for".to_string(),
        });
    };

    let [inner, outer] = flow.radii;
    let gap = outer - inner;
    let shown_speed = speeds[shown_at];
    let mean_of =
        |of: &dyn Fn(&Spun) -> f64| shown.iter().map(of).sum::<f64>() / shown.len() as f64;
    let across: Vec<f64> = (0..flow.cells)
        .map(|cell| (cell as f64 + 0.5) / flow.cells as f64)
        .collect();
    let profile = |name: &str, quantity: &str, y: Vec<f64>| Line {
        name: name.to_string(),
        quantity: Some(quantity.to_string()),
        method: None,
        collision_fraction: None,
        x: across.clone(),
        y,
    };
    // The lines along the speed: from a slow flow to the fastest.
    let fastest = speeds
        .iter()
        .fold(0.0_f64, |fastest, &speed| fastest.max(speed));
    let along: Vec<f64> = evenly(0.0, fastest, 41)[1..].to_vec();
    let along_the_speed = |name: &str, quantity: &str, y: Vec<f64>| Line {
        name: name.to_string(),
        quantity: Some(quantity.to_string()),
        method: None,
        collision_fraction: None,
        x: along.clone(),
        y,
    };
    let predicted_along: Vec<f64> = along.iter().map(|&speed| torque_of(fluid, speed)).collect();
    // The flow that the equations give at the speed that is shown, with
    // the coefficients of the run that is shown.
    let shown_case = short.map_or(cases[0], |short| cases[short]);
    let between = flow_between_cylinders(
        by_the_step(shown_case.method, shown_case.zeta, shown_speed),
        flow.radii,
        shown_speed,
        flow.wall_temperatures,
        flow.cells,
    );
    let warmest = (0..flow.cells)
        .map(|cell| mean_of(&|run| run.temperature[cell]))
        .fold(0.0_f64, f64::max);
    let densest = (0..flow.cells)
        .map(|cell| mean_of(&|run| run.density[cell]))
        .fold(0.0_f64, f64::max);
    let turns_a_second =
        kuhlthau::TURNS_A_SECOND[0] / kuhlthau::speed(inner, kuhlthau::TURNS_A_SECOND[0]);
    let with_slip = torque_with_slip(flow.radii, fluid.slip);
    let lines = vec![
        along_the_speed(
            "the torque that the viscosity of Test 5 predicts",
            OF_THE_TORQUE,
            predicted_along.clone(),
        ),
        along_the_speed(
            "the torque of a slow flow of a gas that slips at the walls",
            OF_THE_TORQUE,
            vec![with_slip; along.len()],
        ),
        along_the_speed(
            "the turns of the inner cylinder in a second, with the air of Kuhlthau's experiment",
            "turns a second",
            along.iter().map(|speed| speed * turns_a_second).collect(),
        ),
        along_the_speed(
            "the torque that the viscosity of Test 5 predicts on the whole length of Kuhlthau's \
             cylinders, in newton metres",
            "torque in newton metres",
            along
                .iter()
                .zip(&predicted_along)
                .map(|(speed, torque)| torque * speed * slow * kuhlthau::newton_metres())
                .collect(),
        ),
        profile(
            "the velocity of the gas around the axis, over the speed of the inner cylinder",
            "velocity across the gap",
            (0..flow.cells)
                .map(|cell| mean_of(&|run| run.velocity[cell]) / shown_speed)
                .collect(),
        ),
        profile(
            "the velocity that the viscosity predicts",
            "velocity across the gap",
            between
                .velocity
                .iter()
                .map(|velocity| velocity / shown_speed)
                .collect(),
        ),
        profile(
            "the temperature of the gas",
            "temperature across the gap",
            (0..flow.cells)
                .map(|cell| mean_of(&|run| run.temperature[cell]))
                .collect(),
        ),
        profile(
            "the temperature that the viscosity and the heat conduction predict",
            "temperature across the gap",
            between.temperature.clone(),
        ),
        profile(
            "the number density of the gas",
            "number density across the gap",
            (0..flow.cells)
                .map(|cell| mean_of(&|run| run.density[cell]))
                .collect(),
        ),
        profile(
            "the number density that the equations predict",
            "number density across the gap",
            between.density.clone(),
        ),
    ];

    let step_of_unit_fraction = gas.model(heated(shown_speed)).time_step(1.0);
    let mut notes = vec![
        format!(
            "The gas is {}: its viscosity is {:.6} and its heat conduction {:.6} at unit \
             temperature, and both rise as the power {} of it. Its slip length is {} and its jump \
             length {}, the ones that the gases of Tests 5 and 6 have at a very short step.",
            gas.name(),
            fluid.viscosity,
            fluid.conduction,
            fluid.exponent,
            fluid.slip,
            fluid.jump,
        ),
        format!(
            "The cylinders have the radii {inner:.2} and {outer:.2}, and the gap between them is \
             {:.1} mean free paths wide. The mean number density of the gas is one. With the air \
             of Kuhlthau's experiment, taken at {} K, a unit of length is {:.4e} m and a thermal \
             speed is {:.1} m/s.",
            gap / MEAN_FREE_PATH,
            kuhlthau::TEMPERATURE,
            kuhlthau::unit_of_length(),
            kuhlthau::thermal_speed(),
        ),
        format!(
            "A slow flow of a gas that slips at the walls has {with_slip:.4} of the torque of one \
             that sticks. The flow is not slow: at the speed {shown_speed} of the inner cylinder \
             the gas is heated to {warmest:.3} of the temperature of the walls at the most, and \
             is {densest:.3} of its mean number density at the densest, and the viscosity \
             predicts {:.4}. The profiles are of that speed, from the run {}, beside what the \
             equations give with the coefficients of that run.",
            exact[shown_at],
            if short.is_some() {
                "at a very short step"
            } else {
                "of the first method"
            },
        ),
        format!(
            "The bound of the collision rate is set for the hottest gas of each speed, so a step \
             of the collision fraction ζ is shorter at a higher speed: {step_of_unit_fraction:.4} \
             ζ mean collision times at the speed {shown_speed}.",
        ),
        if short.is_some() {
            "What a method is to give is set from the run at a very short step at the same speed: \
             what that run measured, times what the prediction changes by from the viscosity, the \
             heat conduction, the slip and the jump of that run to those of the step of the \
             method. For the run at a very short step itself it is the prediction at its own \
             step."
                .to_string()
        } else {
            "What a method is to give is the prediction with the viscosity, the heat conduction, \
             the slip and the jump of its step. There is no run at a very short step to set it \
             from."
                .to_string()
        },
        "Kuhlthau's measured torques are not in this result: they are to be taken from his \
         report (Section 11 of the build plan, item 4). The air of the experiment has a Prandtl \
         number of 0.71 and the gas of this test, which has no rotation of its molecules, 0.67."
            .to_string(),
    ];
    notes.extend(notes_on_what_is_left_out(&flow.left_out(), &left_out));

    let mut result = TestResult {
        test: 9,
        title: TITLE.to_string(),
        gas: gas.name().to_string(),
        version: env!("CARGO_PKG_VERSION").to_string(),
        x: "the speed of the surface of the inner cylinder, in thermal speeds".to_string(),
        particles: flow.particles,
        seeds,
        parameters: BTreeMap::from([
            ("inner_radius".to_string(), inner),
            ("outer_radius".to_string(), outer),
            ("gap_in_mean_free_paths".to_string(), gap / MEAN_FREE_PATH),
            ("cells".to_string(), flow.cells as f64),
            (
                "particles_of_a_cell".to_string(),
                flow.particles_of_a_cell(),
            ),
            ("time".to_string(), flow.time),
            ("settle".to_string(), flow.settle),
            ("short_step".to_string(), flow.short_step),
            ("viscosity".to_string(), fluid.viscosity),
            ("heat_conduction".to_string(), fluid.conduction),
            ("slip".to_string(), fluid.slip),
            ("jump".to_string(), fluid.jump),
            ("torque_with_slip".to_string(), with_slip),
            ("torque_of_a_slow_flow_at_unit_speed".to_string(), slow),
            ("turns_a_second_at_unit_speed".to_string(), turns_a_second),
            (
                "newton_metres_at_unit_torque".to_string(),
                kuhlthau::newton_metres(),
            ),
            ("shown_speed".to_string(), shown_speed),
            ("hottest".to_string(), warmest),
            ("densest".to_string(), densest),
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
    fn the_cylinders_are_those_of_kuhlthau() {
        // Air at 13.3 Pa and 293 K: a mean free path of 0.40 mm.
        assert_close(kuhlthau::mean_free_path(), 3.975e-4, 1e-7);
        assert_close(kuhlthau::thermal_speed(), 290.0, 0.1);
        let [inner, outer] = kuhlthau::radii(false);
        assert_close((outer - inner) / MEAN_FREE_PATH, 31.95, 0.01);
        let [narrow, _] = kuhlthau::radii(true);
        assert_close((outer - narrow) / MEAN_FREE_PATH, 15.60, 0.01);
        // 400 and 1400 turns a second.
        assert_close(kuhlthau::speed(inner, 400.0), 0.4403, 1e-4);
        assert_close(kuhlthau::speed(inner, 1400.0), 1.5409, 1e-4);
        assert_eq!(settings().wall_speeds, [0.4403, 0.8805, 1.2107, 1.5409]);
        // The torque of a slow flow at 400 turns a second, from the
        // viscosity of air, 1.815 × 10⁻⁵ Pa s at 293 K:
        // 4π μ Ω R₁² R₂² L / (R₂² - R₁²).
        let torque =
            4.0 * PI * 1.815e-5 * (2.0 * PI * 400.0) * (0.0508_f64 * 0.0635).powi(2) * 0.0381
                / (0.0635_f64.powi(2) - 0.0508_f64.powi(2));
        let in_the_units_of_the_tests = kuhlthau::speed(inner, 400.0)
            * torque_of_a_slow_flow(Gas::VariableHardSpheres, [inner, outer])
            * kuhlthau::newton_metres();
        assert_close(in_the_units_of_the_tests / torque, 1.0, 5e-3);
    }

    #[test]
    fn the_equations_give_the_flows_that_are_known() {
        let radii = [4.0, 5.0];
        let slow_flow =
            |fluid: Fluid, speed: f64| 2.0 * PI * 2.0 * fluid.viscosity * speed * 4.0 * 25.0 / 9.0;
        // A gas whose coefficients do not rise with the temperature and
        // that sticks to the walls: the torque of a slow flow at any
        // speed, and a temperature that is known in closed form,
        // `T = 1 + (μ a² / κ) (1/R₁² - 1/r²) - c ln(r/R₁)` with
        // `u = a/r + b r`.
        let even = Fluid {
            viscosity: 1.5,
            conduction: 5.0,
            exponent: 0.0,
            slip: 0.0,
            jump: 0.0,
        };
        let speed = 1.2;
        let flow = flow_between_cylinders(even, radii, speed, [1.0, 1.0], 50);
        assert_close(flow.torque / slow_flow(even, speed), 1.0, 1e-9);
        let a = speed * 4.0 * 25.0 / 9.0;
        let heat = 1.5 * a * a / 5.0;
        let c = heat * (1.0 / 16.0 - 1.0 / 25.0) / (5.0_f64 / 4.0).ln();
        for shell in [0, 17, 49] {
            let r = 4.0 + (shell as f64 + 0.5) / 50.0;
            assert_close(flow.velocity[shell], a / r - a * r / 25.0, 1e-9);
            assert_close(
                flow.temperature[shell],
                1.0 + heat * (1.0 / 16.0 - 1.0 / (r * r)) - c * (r / 4.0).ln(),
                1e-9,
            );
        }
        // The gas is thrown outwards, and there is as much of it as there
        // was: a mean number density of one.
        assert!(flow.density[0] < 1.0 && flow.density[49] > 1.0);
        let gas: f64 = (0..50)
            .map(|shell| flow.density[shell] * (4.0 + (shell as f64 + 0.5) / 50.0) / 50.0)
            .sum();
        // (Added up shell by shell, which is right to a part in 10⁵.)
        assert_close(gas, 4.5, 1e-4);

        // A slow flow of a gas that slips: the closed form, whatever its
        // coefficients do with the temperature.
        let slips = Fluid {
            exponent: 0.77,
            slip: 0.05,
            jump: 0.1,
            ..even
        };
        let flow = flow_between_cylinders(slips, radii, 1e-3, [1.0, 1.0], 50);
        assert_close(
            flow.torque / slow_flow(slips, 1e-3),
            torque_with_slip(radii, 0.05),
            1e-7,
        );
        assert_close(
            flow.velocity[20] / 1e-3,
            velocity_with_slip(radii, 0.05, 4.0 + 20.5 / 50.0),
            1e-7,
        );

        // A fast flow: the work of the inner cylinder leaves as heat at
        // the two walls, the gas is hotter than both, and being hotter
        // it passes more torque.
        let fast = flow_between_cylinders(slips, radii, 1.5, [1.0, 1.0], 50);
        assert!(fast.torque / slow_flow(slips, 1.5) > torque_with_slip(radii, 0.05) * 1.02);
        assert!(fast.temperature.iter().all(|&t| t > 1.0));
        let work = fast.torque * 1.5 / 4.0;
        assert!(fast.heat_to_the_outer_cylinder > 0.3 * work);
        assert!(fast.heat_to_the_outer_cylinder < 0.7 * work);
        // A method whose step makes the gas more viscous passes more.
        let more = flow_between_cylinders(slips.by_the_step(1.1, 1.1), radii, 1.5, [1.0, 1.0], 50);
        let ratio = more.torque / fast.torque;
        assert!(ratio > 1.05 && ratio < 1.1, "{ratio}");
    }

    #[test]
    fn a_gas_that_slips_passes_less_torque() {
        let radii = [4.0, 5.0];
        assert_close(torque_with_slip(radii, 0.0), 1.0, 0.0);
        let slip = 0.05;
        let u = |r: f64| velocity_with_slip(radii, slip, r);
        // The rate of shear `r d(u/r)/dr` at each wall, by a small step.
        let shear = |r: f64| r * (u(r + 1e-6) / (r + 1e-6) - u(r - 1e-6) / (r - 1e-6)) / 2e-6;
        // The gas is slower than the inner wall and faster than the outer
        // one, by the slip length times the rate of shear there.
        assert_close(u(4.0), 1.0 + slip * shear(4.0), 1e-8);
        assert_close(u(5.0), -slip * shear(5.0), 1e-8);
        // The same angular momentum crosses every surface: r³ d(u/r)/dr.
        let crossing = |r: f64| r * r * shear(r);
        assert_close(crossing(4.2), crossing(4.9), 1e-7);
        // And it is the torque of the form: -2 a, with G / G₀ = a (R₂² - R₁²) / (R₁ R₂²).
        assert_close(
            -crossing(4.5) * 9.0 / (2.0 * 4.0 * 25.0),
            torque_with_slip(radii, slip),
            1e-7,
        );
        // Without slip the gas has the speeds of the walls.
        assert_close(velocity_with_slip(radii, 0.0, 4.0), 1.0, 1e-14);
        assert_close(velocity_with_slip(radii, 0.0, 5.0), 0.0, 1e-14);
    }
}
