//! Test 11: vortices between two cylinders.
//!
//! The cylinders of Test 9, with the inner one turning faster. Above a
//! critical speed the flow around the axis does not stay as it is: the
//! gas near the inner cylinder is thrown outwards, and rings of vortices
//! form, one above the other, each as high as the gap is wide (Taylor
//! 1923). The gas is now followed along the radius and along the axis,
//! and is the same at every angle.
//!
//! Each run starts from the flow without vortices and is left to itself:
//! the vortices grow out of the scatter of the particles. Measured, at
//! several speeds of the inner cylinder: how fast the vortices grow, how
//! strong they are in the end, the torque that the gas then passes to the
//! outer cylinder, and from these the critical speed.
//!
//! Against: the critical speed that the viscosity of Test 5 predicts, and
//! the same flow at a step so short that the method no longer matters,
//! made with Bird's scheme.
//!
//! # The gas and the cylinders
//!
//! The radii are in the units of the tests, and so the density of the
//! gas is set by them: cylinders twice as large in mean free paths are
//! the same cylinders in a gas twice as dense. The gas of Kuhlthau's
//! experiment at 13.3 Pa is too thin for vortices at any speed: turned
//! faster it is heated and becomes more viscous, and its Reynolds number
//! does not get above some 90 where vortices need 95 ([`reynolds_number`],
//! [`CRITICAL_REYNOLDS_NUMBER`]). The test as it stands has the cylinders
//! of the wider gap in a gas of twice that density.
//!
//! The ends are mirrors, a gap apart: one vortex has room between them.
//! In cylinders without ends the vortices that form first are 1.003 gaps
//! high, so this is the flow of long cylinders to three parts in a
//! thousand.
//!
//! # The number density of a cell
//!
//! The gas is followed in 14 400 cells, and a cell has some forty
//! particles, where the cells of the tests before have hundreds. The
//! number of particles of a cell at a step then scatters by a sixth, and
//! the collision fraction of the cell with it: over a run, some cell at
//! some step is above the longest step of the second order and of the
//! third, and the run is refused. So the number density that a collision
//! step is given is the mean of the cell over its last steps,
//! [`DENSITY_OF_A_CELL`], for every method alike (Section 11 of the
//! build plan, item 3).
//!
//! # How the vortices are measured
//!
//! The velocity along the radius of a ring of `n` vortices between the
//! mirrors goes as `cos(nπ z/H)` along the axis, and is largest in the
//! middle of the gap. The strength of the vortices is
//!
//! ```text
//! a_n = (2 / cells) Σ v_r(cell) sin(π x) cos(nπ z/H),
//! ```
//!
//! with `x` from 0 at the inner cylinder to 1 at the outer one: the
//! largest speed along the radius, if the vortices have just that shape.
//! It is taken from the mean velocity of the cells over a stretch of
//! time, for `n` from 1 to [`MODES`], and the vortices of a run are those
//! of the `n` that is strongest in its last quarter. Its sign, which way
//! the vortices turn, is left to chance, and the strength is given
//! without it.
//!
//! The scatter of the particles alone gives every `a_n` a strength of
//! about `2 / √N` with `N` particles, [`scatter`]: a run has vortices
//! if it ends with more than [`ABOVE_THE_SCATTER`] times that.
//!
//! - **The strength in the end** is the mean of the last quarter of the
//!   run, over the speed of the inner cylinder.
//! - **The growth rate** is the slope of the logarithm of the strength
//!   against the time, from where it is a tenth of the strength in the
//!   end to where it is half of it. Nothing, where there are no vortices
//!   or fewer than three stretches of time between the two.
//! - **The torque** is counted as in Test 9, over the last quarter of the
//!   run, and given over the torque of the flow without vortices that the
//!   viscosity predicts. Vortices carry angular momentum across the gap,
//!   and raise it.
//! - **The critical speed.** Just above it the square of the strength
//!   grows in proportion to the speed above it. So it is where the
//!   straight line through the squares of the strengths of the speeds
//!   that have vortices comes down to nothing. It needs two such speeds.
//!
//! Vortices grow out of the scatter of the particles, and when they
//! begin to is left to chance: just above the critical speed, where they
//! grow slowly, one run can be thousands of mean collision times behind
//! another. A run whose vortices are more than [`STILL_GROWING`] times as
//! strong in the second half of its last quarter as in the first half
//! was not long enough: its strength in the end and its torque are too
//! low, the result says so, and its speed is left out of the critical
//! speed.
//!
//! # What the viscosity predicts
//!
//! Vortices form in a liquid between cylinders of the radius ratio 0.8
//! when the Reynolds number `U d / ν` is above 94.73, with `d` the gap
//! and `ν` the kinematic viscosity. The gas is not a liquid: it slips at
//! the walls, is hotter in the middle of the gap and denser at the outer
//! cylinder. Its Reynolds number is taken with the speed of the gas at
//! the inner cylinder, the mean number density, and the viscosity at the
//! mean temperature of the gap, all from the flow without vortices that
//! the equations of Test 9 give: [`reynolds_number`]. The critical speed
//! that the viscosity predicts is the speed at which that is 94.73. It
//! is an estimate, and not exact as the predictions of the tests before
//! are: what is exact is how it moves with the viscosity of a method.
//!
//! A method at a step has its own viscosity and heat conduction
//! ([`coefficient_by_the_step`]). What it is to give for the critical
//! speed is set from the run at a very short step: the speed at which
//! the gas of the method has the Reynolds number that the gas of that
//! run has at its critical speed.

use std::collections::BTreeMap;
use std::f64::consts::PI;

use hdsmc::Tally;
use hdsmc::cylinders::{Cylinder, Cylinders, Ends, Refused, Shape, Shells, Walls};
use hdsmc::domain::Density;
use hdsmc::math::{ln, pow};
use libm::{cos, sin};

use crate::flow::{
    Gas, MEAN_FREE_PATH, Turns, coefficient_by_the_step, notes_on_what_is_left_out,
    runs_of_every_case, slope,
};
use crate::method::{InCells, Kept, Method};
use crate::request::{Flow, Request, methods_of_every_comparison, stream, stream_of};
use crate::result::{Counted, Curve, Line, Measured, Point, TestResult};
use crate::test_5::{Case, cases_of};
use crate::test_9::{
    Fluid, fill_as_the_equations_give, flow_between_cylinders, kuhlthau, torque_of_a_slow_flow,
};

pub const TITLE: &str = "Vortices between two cylinders";
pub const GAS: &str = "variable hard spheres";

const OF_THE_STRENGTH: &str =
    "the strength of the vortices in the end, over the speed of the inner cylinder";
const OF_THE_GROWTH: &str = "the growth rate of the vortices";
const OF_THE_TORQUE: &str =
    "the torque on the outer cylinder, over that of the flow without vortices";
const OF_THE_CRITICAL_SPEED: &str = "the critical speed";

/// The Reynolds number above which vortices form in a liquid between an
/// inner cylinder that turns and an outer one at rest, of the radius
/// ratio 0.8: the speed of the inner cylinder times the gap, over the
/// kinematic viscosity. It is the least speed at which the equations of
/// a small disturbance of the flow have a solution that does not die
/// (Taylor 1923), 94.734 by finite differences, with vortices 1.003 gaps
/// high, and the value of the tables (DiPrima and Swinney 1981). The same
/// calculation gives 68.19 for the radius ratio 0.5 and 131.61 for 0.9.
pub const CRITICAL_REYNOLDS_NUMBER: f64 = 94.73;

/// The radius ratio that [`CRITICAL_REYNOLDS_NUMBER`] is of.
pub const RADIUS_RATIO: f64 = 0.8;

/// How many times denser the gas of the test is than that of Kuhlthau's
/// experiment at 13.3 Pa.
pub const DENSER: f64 = 2.0;

/// The number density that the collision step of a cell is given: the
/// mean of the cell over its last 200 steps or so.
pub const DENSITY_OF_A_CELL: Density = Density::Averaged { steps: 200.0 };

/// The rings of vortices that are looked for: from one to this many
/// between the mirrors.
pub const MODES: usize = 4;

/// The stretches of time that a run is cut into.
pub const STRETCHES: usize = 80;

/// The vortices of a run were still growing in the end if they are this
/// many times as strong in the second half of its last quarter as in the
/// first half.
pub const STILL_GROWING: f64 = 1.1;

/// A run has vortices if its strength in the end is this many times
/// what the scatter of its particles gives.
pub const ABOVE_THE_SCATTER: f64 = 5.0;

/// What the test runs with, unless the request says otherwise: sized for
/// the runs that the article shows, which take hours on a laptop.
pub fn settings() -> Flow {
    let radii = kuhlthau::radii(false).map(|radius| (DENSER * radius * 100.0).round() / 100.0);
    let gap = radii[1] - radii[0];
    Flow {
        particles: 600_000,
        runs: 2,
        seed: 1,
        collision_fractions: vec![0.3],
        methods: methods_of_every_comparison(),
        time: 20_000.0,
        settle: 0.0,
        cells: 120,
        length: 40.0,
        gas: Gas::VariableHardSpheres,
        wall_speed: 0.6,
        wall_temperatures: [1.0, 1.0],
        turns: vec![Turns::InTurn],
        short_step: 0.1,
        beam_share: 0.1,
        beam_speed: 4.0,
        wave_runs: 0,
        wave_length: 100.0,
        radii,
        wall_speeds: vec![1.5, 1.9, 2.1, 2.3],
        height: gap,
        layers: 120,
    }
}

fn refused(refused: Refused) -> String {
    refused.to_string()
}

/// The Reynolds number of the flow without vortices of `fluid` between
/// the cylinders, with the inner one at the speed `speed`: the speed of
/// the gas at the inner cylinder times the gap and the mean number
/// density, over the viscosity at the mean temperature of the gap.
pub fn reynolds_number(fluid: Fluid, radii: [f64; 2], speed: f64, walls: [f64; 2]) -> f64 {
    let shells = 100;
    let flow = flow_between_cylinders(fluid, radii, speed, walls, shells);
    let [inner, outer] = radii;
    let width = (outer - inner) / shells as f64;
    // The gas at the inner cylinder: on from the two shells next to it.
    let at_the_wall = 1.5 * flow.velocity[0] - 0.5 * flow.velocity[1];
    // The mean temperature, over the gas.
    let (mut gas, mut warmth) = (0.0, 0.0);
    for shell in 0..shells {
        let ring = flow.density[shell] * (inner + (shell as f64 + 0.5) * width);
        gas += ring;
        warmth += ring * flow.temperature[shell];
    }
    at_the_wall * (outer - inner) / (fluid.viscosity * pow(warmth / gas, fluid.exponent))
}

/// The speed of the inner cylinder at which `fluid` has the Reynolds
/// number `reynolds`, by halving between `from` and `to`. Nothing, if it
/// is not between them: a gas that is heated has a largest Reynolds
/// number, and this is the speed below it.
pub fn speed_of(
    fluid: Fluid,
    radii: [f64; 2],
    walls: [f64; 2],
    reynolds: f64,
    [from, to]: [f64; 2],
) -> Option<f64> {
    let of = |speed: f64| reynolds_number(fluid, radii, speed, walls);
    if of(from) > reynolds || of(to) < reynolds {
        return None;
    }
    let (mut low, mut high) = (from, to);
    for _ in 0..40 {
        let middle = 0.5 * (low + high);
        if of(middle) < reynolds {
            low = middle;
        } else {
            high = middle;
        }
    }
    Some(0.5 * (low + high))
}

/// The strength that the scatter of `particles` particles alone gives a
/// ring of vortices: `2 / √N` thermal speeds.
pub fn scatter(particles: usize) -> f64 {
    2.0 / (particles as f64).sqrt()
}

/// How much hotter than its walls the gas can get, as in Test 9.
fn heated(speed: f64) -> f64 {
    1.1 + speed * speed / 12.0
}

/// What one run measured.
struct Swirled {
    /// The strength of each ring of vortices, with its sign, in each
    /// stretch of time: `strength[n - 1][stretch]`.
    strength: Vec<Vec<f64>>,
    /// The torque on a unit of height of the outer cylinder in each
    /// stretch of time, over that of the flow without vortices.
    torque: Vec<f64>,
    /// The velocity along the radius in the middle of the gap, at each
    /// height, in the last quarter of the run.
    along_the_axis: Vec<f64>,
    tally: Tally,
}

impl Swirled {
    /// The last quarter of the stretches.
    fn end(&self) -> std::ops::Range<usize> {
        let stretches = self.torque.len();
        stretches - (stretches / 4).max(1)..stretches
    }

    /// The ring of vortices that is strongest in the end, from 0, and its
    /// strength there.
    fn strongest(&self) -> (usize, f64) {
        let end = self.end();
        (0..self.strength.len())
            .map(|mode| {
                let mean = self.strength[mode][end.clone()]
                    .iter()
                    .map(|a| a.abs())
                    .sum::<f64>()
                    / end.len() as f64;
                (mode, mean)
            })
            .fold(
                (0, 0.0),
                |best, now| if now.1 > best.1 { now } else { best },
            )
    }

    /// Whether the vortices were still growing in the end: there are
    /// some, more than `least`, in the second half of the last quarter,
    /// and they are more than [`STILL_GROWING`] times as strong there as
    /// in the first half.
    fn still_growing(&self, least: f64) -> bool {
        let (mode, _) = self.strongest();
        let end = self.end();
        let half = end.start + end.len() / 2;
        if half == end.start {
            return false;
        }
        let mean = |stretches: std::ops::Range<usize>| {
            let count = stretches.len() as f64;
            self.strength[mode][stretches]
                .iter()
                .map(|a| a.abs())
                .sum::<f64>()
                / count
        };
        let late = mean(half..end.end);
        late > least && late > STILL_GROWING * mean(end.start..half)
    }

    /// The torque in the end.
    fn torque_in_the_end(&self) -> f64 {
        let end = self.end();
        self.torque[end.clone()].iter().sum::<f64>() / end.len() as f64
    }

    /// The growth rate, for stretches of the length `stretch`: nothing,
    /// if there are fewer than three stretches between a tenth and a half
    /// of the strength in the end.
    fn growth_rate(&self, stretch: f64) -> Option<f64> {
        let (mode, in_the_end) = self.strongest();
        let strength: Vec<f64> = self.strength[mode].iter().map(|a| a.abs()).collect();
        let to = strength.iter().position(|&a| a >= 0.5 * in_the_end)?;
        let from = strength[..to]
            .iter()
            .rposition(|&a| a < 0.1 * in_the_end)
            .map_or(0, |below| below + 1);
        if to < from + 3 {
            return None;
        }
        let times: Vec<f64> = (from..to).map(|k| (k as f64 + 0.5) * stretch).collect();
        let logarithms: Vec<f64> = strength[from..to].iter().map(|&a| ln(a)).collect();
        Some(slope(&times, &logarithms))
    }
}

fn swirled(
    flow: &Flow,
    speed: f64,
    place: usize,
    case: &Case,
    seed: u64,
) -> Result<Swirled, String> {
    let hottest = heated(speed) * flow.wall_temperatures[0].max(flow.wall_temperatures[1]);
    let gas = flow.gas.model(hottest);
    let time_step = gas.time_step(case.zeta);
    let (shells, layers) = (flow.cells, flow.layers);
    let shape = Shape {
        inner_radius: flow.radii[0],
        outer_radius: flow.radii[1],
        height: flow.height,
        shells,
        layers,
        spacing: Shells::EqualWidth,
    };
    let walls = Walls {
        inner: Cylinder::turning(flow.wall_temperatures[0], speed),
        outer: Cylinder::at_rest(flow.wall_temperatures[1]),
        ends: Ends::Mirrors,
    };
    let [inner, outer] = flow.radii;
    let volume = PI * (outer * outer - inner * inner) * flow.height;
    let per_particle = volume / flow.particles as f64;
    let mut cylinders: Cylinders<Kept> =
        Cylinders::new(shape, walls, per_particle).with_density(DENSITY_OF_A_CELL);
    // The flow without vortices that the equations give.
    let without = flow_between_cylinders(
        Fluid::of(flow.gas),
        flow.radii,
        speed,
        flow.wall_temperatures,
        shells,
    );
    fill_as_the_equations_give(
        &mut cylinders,
        flow.particles,
        &without,
        &mut stream(seed, &[20 + place as u64]),
    );

    let mut scheme = InCells::new(case.method, case.zeta);
    let mut rng = stream_of(seed, case.method, case.zeta, 20 + place as u64);
    let splitting = flow.turns[0].splitting();
    let steps_of_a_stretch = ((flow.time / STRETCHES as f64 / time_step).round() as usize).max(1);
    // The gas is looked at once in a mean collision time.
    let every = ((1.0 / time_step).round() as usize).max(1);
    // The shape that the velocity along the radius is held against.
    let across: Vec<f64> = (0..shells)
        .map(|shell| sin(PI * (shell as f64 + 0.5) / shells as f64))
        .collect();
    let along: Vec<Vec<f64>> = (1..=MODES)
        .map(|n| {
            (0..layers)
                .map(|layer| cos(n as f64 * PI * (layer as f64 + 0.5) / layers as f64))
                .collect()
        })
        .collect();

    let mut strength: Vec<Vec<f64>> = (0..MODES).map(|_| Vec::with_capacity(STRETCHES)).collect();
    let mut torque = Vec::with_capacity(STRETCHES);
    let mut tally = Tally::new();
    let mut in_the_end = cylinders.profile();
    let last_quarter = STRETCHES - (STRETCHES / 4).max(1);
    for stretch in 0..STRETCHES {
        cylinders.clear_counts();
        let mut profile = cylinders.profile();
        for step in 0..steps_of_a_stretch {
            cylinders
                .advance(&mut scheme, &gas, time_step, splitting, &mut rng)
                .map_err(refused)?;
            if step % every == 0 {
                cylinders.sample(&mut profile);
            }
        }
        for (mode, along) in along.iter().enumerate() {
            let mut sum = 0.0;
            for (layer, along) in along.iter().enumerate() {
                for (shell, across) in across.iter().enumerate() {
                    let velocity = profile.velocity(cylinders.cell(shell, layer))[0];
                    sum += velocity * across * along;
                }
            }
            strength[mode].push(2.0 * sum / (shells * layers) as f64);
        }
        let elapsed = steps_of_a_stretch as f64 * time_step;
        let faces = 1..shells;
        let crossed = faces
            .clone()
            .map(|face| cylinders.crossed(face).angular_momentum)
            .sum::<f64>()
            / faces.len() as f64
            * per_particle
            / (elapsed * flow.height);
        torque.push(crossed / without.torque);
        tally.add_tally(cylinders.tally());
        if stretch >= last_quarter {
            in_the_end.add(&profile);
        }
    }
    Ok(Swirled {
        strength,
        torque,
        along_the_axis: (0..layers)
            .map(|layer| in_the_end.velocity(cylinders.cell(shells / 2, layer))[0])
            .collect(),
        tally,
    })
}

/// Where the straight line through the squares of the strengths of the
/// speeds that have vortices comes down to nothing. Nothing, with fewer
/// than two such speeds, or if the line does not rise with the speed.
pub fn critical_speed(speeds: &[f64], strengths: &[f64], least: f64) -> Option<f64> {
    let with: Vec<(f64, f64)> = speeds
        .iter()
        .zip(strengths)
        .filter(|&(_, &strength)| strength > least)
        .map(|(&speed, &strength)| (speed, strength * strength))
        .collect();
    if with.len() < 2 {
        return None;
    }
    let (x, y): (Vec<f64>, Vec<f64>) = with.into_iter().unzip();
    let rise = slope(&x, &y);
    if rise <= 0.0 {
        return None;
    }
    let mean = |of: &[f64]| of.iter().sum::<f64>() / of.len() as f64;
    Some(mean(&x) - mean(&y) / rise)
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
    if flow.cells < 4 || flow.layers < 2 * MODES {
        return Err(format!(
            "the test needs 4 shells and {} layers at the least",
            2 * MODES
        ));
    }
    let cases = cases_of(&flow);
    let mut speeds = flow.wall_speeds.clone();
    speeds.sort_by(f64::total_cmp);
    let seeds = flow.seeds();
    let gas = flow.gas;
    let fluid = Fluid::of(gas);
    let [inner, outer] = flow.radii;
    let gap = outer - inner;
    let stretch = {
        // As long as the stretches of the runs at the first speed: they
        // differ from speed to speed by less than a step.
        flow.time / STRETCHES as f64
    };
    let by_the_step = |method: Method, zeta: f64, speed: f64| {
        let hottest = heated(speed) * flow.wall_temperatures[0].max(flow.wall_temperatures[1]);
        let step = gas.model(hottest).time_step(zeta);
        fluid.by_the_step(
            coefficient_by_the_step(method, step / gas.time_of_the_stress()),
            coefficient_by_the_step(method, step / gas.time_of_the_heat_flux()),
        )
    };
    let reynolds_of = |fluid: Fluid, speed: f64| {
        reynolds_number(fluid, flow.radii, speed, flow.wall_temperatures)
    };
    let fastest = speeds[speeds.len() - 1];
    let search = [0.05, 2.0 * fastest];

    // Every case at every speed: the job `speed × cases + case`.
    let made = runs_of_every_case(speeds.len() * cases.len(), &seeds, |job, seed| {
        let (place, case) = (job / cases.len(), job % cases.len());
        swirled(&flow, speeds[place], place, &cases[case], seed)
    });
    let at = |place: usize, case: usize| &made[place * cases.len() + case];

    let least = ABOVE_THE_SCATTER * scatter(flow.particles);
    let short = cases.iter().position(|case| case.at_a_very_short_step);
    // The mean of a number over the runs of a case at a speed.
    let mean_at = |place: usize, case: usize, of: &dyn Fn(&Swirled) -> f64| -> Option<f64> {
        let runs = at(place, case).as_ref().ok()?;
        Some(runs.iter().map(of).sum::<f64>() / runs.len() as f64)
    };
    // Whether a run of a case at a speed was not long enough.
    let still_growing = |place: usize, case: usize| {
        at(place, case)
            .as_ref()
            .is_ok_and(|runs| runs.iter().any(|run| run.still_growing(least)))
    };
    // The critical speed of a case, from the mean strengths of its runs
    // and from those of each run by itself. A speed at which a run was
    // not long enough is left out.
    let critical_of = |case: usize| -> Option<(f64, Vec<f64>)> {
        let mut places = Vec::new();
        let mut strengths = Vec::new();
        for place in 0..speeds.len() {
            if still_growing(place, case) {
                continue;
            }
            if let Some(strength) = mean_at(place, case, &|run| run.strongest().1) {
                places.push(place);
                strengths.push(strength);
            }
        }
        let of_these: Vec<f64> = places.iter().map(|&place| speeds[place]).collect();
        let of_the_means = critical_speed(&of_these, &strengths, least)?;
        let run_by_run = (0..seeds.len())
            .filter_map(|run| {
                let strengths: Vec<f64> = places
                    .iter()
                    .map(|&place| {
                        at(place, case)
                            .as_ref()
                            .map_or(0.0, |runs| runs[run].strongest().1)
                    })
                    .collect();
                critical_speed(&of_these, &strengths, least)
            })
            .collect();
        Some((of_the_means, run_by_run))
    };
    let predicted_critical = speed_of(
        fluid,
        flow.radii,
        flow.wall_temperatures,
        CRITICAL_REYNOLDS_NUMBER,
        search,
    );
    let critical_of_the_short_step = short.and_then(&critical_of);

    let mut left_out = Vec::new();
    let mut not_long_enough = Vec::new();
    let mut curves = Vec::new();
    let mut lines = Vec::new();
    let times: Vec<f64> = (0..STRETCHES).map(|k| (k as f64 + 0.5) * stretch).collect();
    for (index, case) in cases.iter().enumerate() {
        let mut of_the_strength = Vec::new();
        let mut of_the_growth = Vec::new();
        let mut of_the_torque = Vec::new();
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
            if still_growing(place, index) {
                not_long_enough.push(format!(
                    "{} at ζ = {} at the speed {speed}",
                    case.method.label(),
                    case.zeta
                ));
            }
            // Held against the run at a very short step, where there is
            // one: there is no exact answer to hold a run against.
            let point = |of: &dyn Fn(&Swirled) -> Option<f64>| -> Option<Point> {
                let measured: Vec<f64> = runs.iter().filter_map(of).collect();
                if measured.is_empty() {
                    return None;
                }
                let against = short
                    .and_then(|short| at(place, short).as_ref().ok())
                    .map(|runs| runs.iter().filter_map(of).collect::<Vec<f64>>())
                    .filter(|of_the_short_step| !of_the_short_step.is_empty())
                    .map(|of_the_short_step| {
                        of_the_short_step.iter().sum::<f64>() / of_the_short_step.len() as f64
                    });
                let exact = against.unwrap_or(measured.iter().sum::<f64>() / measured.len() as f64);
                let off: Vec<f64> = measured.iter().map(|measured| measured - exact).collect();
                Some(Point {
                    x: speed,
                    quantity: None,
                    measured: Measured::of(&measured),
                    exact,
                    predicted: None,
                    off: Measured::of(&off),
                    pairs_for_each_particle: None,
                })
            };
            of_the_strength.extend(point(&|run| Some(run.strongest().1 / speed)));
            of_the_growth.extend(point(&|run| {
                (run.strongest().1 > least)
                    .then(|| run.growth_rate(stretch))
                    .flatten()
            }));
            of_the_torque.extend(point(&|run| Some(run.torque_in_the_end())));

            // The strength along the time, of the mean of the runs.
            let mode = runs[0].strongest().0;
            lines.push(Line {
                name: format!(
                    "the strength of the vortices along the time, over the speed {speed} of the \
                     inner cylinder: {} ring{} between the mirrors",
                    mode + 1,
                    if mode == 0 { "" } else { "s" },
                ),
                quantity: Some("the strength of the vortices along the time".to_string()),
                method: Some(case.method),
                collision_fraction: Some(case.zeta),
                x: times.clone(),
                y: (0..STRETCHES)
                    .map(|k| {
                        runs.iter()
                            .map(|run| run.strength[run.strongest().0][k].abs())
                            .sum::<f64>()
                            / (runs.len() as f64 * speed)
                    })
                    .collect(),
            });
        }
        if of_the_strength.is_empty() {
            continue;
        }
        let very_short = if case.at_a_very_short_step {
            ", at a very short step"
        } else {
            ""
        };
        let mut push = |quantity: &str, points: Vec<Point>| {
            if !points.is_empty() {
                curves.push(Curve {
                    quantity: format!("{quantity}{very_short}"),
                    method: case.method,
                    label: case.method.label(),
                    collision_fraction: Some(case.zeta),
                    longest_step: case.method.longest_step(),
                    points,
                    counted: Counted::from(&tally),
                });
            }
        };
        push(OF_THE_STRENGTH, of_the_strength);
        push(OF_THE_GROWTH, of_the_growth);
        push(OF_THE_TORQUE, of_the_torque);

        // The critical speed: one point, at the collision fraction.
        if let Some((critical, run_by_run)) = critical_of(index) {
            let exact = predicted_critical.unwrap_or(critical);
            // What the method is to give: the speed at which its gas has
            // the Reynolds number that the gas of the run at a very short
            // step has at the critical speed of that run.
            let predicted = match (
                case.at_a_very_short_step,
                short,
                &critical_of_the_short_step,
            ) {
                (false, Some(short), Some((of_the_short_step, _))) => {
                    let short = cases[short];
                    let reynolds = reynolds_of(
                        by_the_step(short.method, short.zeta, *of_the_short_step),
                        *of_the_short_step,
                    );
                    // The gas of the method, by its step at a speed near
                    // the critical one: the step changes little with it.
                    speed_of(
                        by_the_step(case.method, case.zeta, *of_the_short_step),
                        flow.radii,
                        flow.wall_temperatures,
                        reynolds,
                        search,
                    )
                }
                _ => None,
            };
            let measured = if run_by_run.len() > 1 {
                Measured {
                    mean: critical,
                    ..Measured::of(&run_by_run)
                }
            } else {
                Measured::known(critical, seeds.len())
            };
            let off: Vec<f64> = run_by_run.iter().map(|critical| critical - exact).collect();
            curves.push(Curve {
                quantity: format!("{OF_THE_CRITICAL_SPEED}{very_short}"),
                method: case.method,
                label: case.method.label(),
                collision_fraction: None,
                longest_step: case.method.longest_step(),
                points: vec![Point {
                    x: case.zeta,
                    quantity: None,
                    measured,
                    exact,
                    predicted,
                    off: if off.is_empty() {
                        Measured::known(critical - exact, seeds.len())
                    } else {
                        Measured::of(&off)
                    },
                    pairs_for_each_particle: None,
                }],
                counted: Counted::from(&tally),
            });
        }
    }
    if curves.is_empty() {
        return Err(match left_out.first() {
            Some((_, _, why)) => format!("every run was refused: {why}"),
            None => "no method takes a step that is asked for".to_string(),
        });
    }

    // The flow that is shown: the fastest of the very short step, or of
    // the first case that was run.
    let shown = short
        .into_iter()
        .chain(0..cases.len())
        .find_map(|case| at(speeds.len() - 1, case).as_ref().ok());
    if let Some(shown) = shown {
        let layers = flow.layers;
        // The runs turn either way: each is turned to go outwards at the
        // first mirror before the mean is taken.
        let mean: Vec<f64> = (0..layers)
            .map(|layer| {
                shown
                    .iter()
                    .map(|run| {
                        let (mode, _) = run.strongest();
                        let end = run.end();
                        let sign = run.strength[mode][end].iter().sum::<f64>().signum();
                        sign * run.along_the_axis[layer]
                    })
                    .sum::<f64>()
                    / (shown.len() as f64 * fastest)
            })
            .collect();
        lines.push(Line {
            name: format!(
                "the velocity along the radius in the middle of the gap in the end, over the \
                 speed {fastest} of the inner cylinder"
            ),
            quantity: Some("velocity along the axis".to_string()),
            method: None,
            collision_fraction: None,
            x: (0..layers)
                .map(|layer| (layer as f64 + 0.5) / layers as f64)
                .collect(),
            y: mean,
        });
    }
    // The Reynolds number of the gas along the speed.
    let along: Vec<f64> = (1..=40).map(|k| 1.25 * fastest * k as f64 / 40.0).collect();
    lines.push(Line {
        name: "the Reynolds number of the flow without vortices".to_string(),
        quantity: Some("Reynolds number".to_string()),
        method: None,
        collision_fraction: None,
        y: along
            .iter()
            .map(|&speed| reynolds_of(fluid, speed))
            .collect(),
        x: along,
    });

    let width = gap / flow.cells as f64;
    let turns_a_second = kuhlthau::TURNS_A_SECOND[0]
        / kuhlthau::speed(kuhlthau::radii(false)[0], kuhlthau::TURNS_A_SECOND[0]);
    let denser = inner / kuhlthau::radii(false)[0];
    let mut notes = vec![
        format!(
            "The gas is {}, with the viscosity, the heat conduction, the slip and the jump of \
             Test 9. The cylinders have the radii {inner:.2} and {outer:.2}: the gap is {:.1} \
             mean free paths wide, and the mirrors are {:.3} gaps apart. They are Kuhlthau's \
             cylinders in a gas {denser:.2} times as dense as his at 13.3 Pa.",
            gas.name(),
            gap / MEAN_FREE_PATH,
            flow.height / gap,
        ),
        format!(
            "A cell is {:.2} mean free paths wide and {:.2} high, and has {:.0} particles on \
             average, and the number density that its collision step is given is its mean over \
             its last 200 steps. The scatter of the particles alone gives a ring of vortices the \
             strength {:.4}, and a run has vortices if it ends with more than {least:.4}.",
            width / MEAN_FREE_PATH,
            flow.height / flow.layers as f64 / MEAN_FREE_PATH,
            flow.particles_of_a_cell(),
            scatter(flow.particles),
        ),
        match predicted_critical {
            Some(critical) => format!(
                "The viscosity predicts vortices above the speed {critical:.3}, where the \
                 Reynolds number of the flow without them is {CRITICAL_REYNOLDS_NUMBER}: an \
                 estimate, for a gas that slips, is heated and is thrown outwards. The exact \
                 answer of a critical speed in this result is that estimate.",
            ),
            None => format!(
                "The Reynolds number of the flow without vortices does not reach \
                 {CRITICAL_REYNOLDS_NUMBER} below twice the fastest speed of the test: the \
                 viscosity predicts no vortices.",
            ),
        },
        if short.is_some() {
            "There is no exact answer for the strength, the growth rate and the torque: each is \
             held against the same flow at a very short step, which is the exact answer of its \
             points. What a method is to give for the critical speed is the speed at which its \
             gas has the Reynolds number that the gas of the run at a very short step has at the \
             critical speed of that run."
                .to_string()
        } else {
            "There is no run at a very short step to hold the methods against: the exact answer \
             of a point is its own mean."
                .to_string()
        },
        format!(
            "Each run is cut into {STRETCHES} stretches of {stretch:.0} mean collision times. \
             The strength in the end and the torque are of the last quarter of the run.",
        ),
    ];
    if (inner / outer - RADIUS_RATIO).abs() > 0.005 {
        notes.push(format!(
            "The radius ratio of the cylinders is {:.3}, and the critical Reynolds number is \
             that of {RADIUS_RATIO}.",
            inner / outer,
        ));
    }
    if !not_long_enough.is_empty() {
        notes.push(format!(
            "The runs were not long enough for {}: the vortices were still growing in the end, \
             more than {STILL_GROWING} times as strong in the second half of the last quarter as \
             in the first. The strength in the end and the torque there are too low, and the \
             speed is left out of the critical speed.",
            not_long_enough.join(", "),
        ));
    }
    notes.extend(notes_on_what_is_left_out(&flow.left_out(), &left_out));

    let mut result = TestResult {
        test: 11,
        title: TITLE.to_string(),
        gas: gas.name().to_string(),
        version: env!("CARGO_PKG_VERSION").to_string(),
        x: "the speed of the surface of the inner cylinder, in thermal speeds".to_string(),
        particles: flow.particles,
        seeds,
        parameters: BTreeMap::from([
            ("inner_radius".to_string(), inner),
            ("outer_radius".to_string(), outer),
            ("height".to_string(), flow.height),
            ("gap_in_mean_free_paths".to_string(), gap / MEAN_FREE_PATH),
            ("denser_than_kuhlthau".to_string(), denser),
            ("cells".to_string(), flow.cells as f64),
            ("layers".to_string(), flow.layers as f64),
            (
                "particles_of_a_cell".to_string(),
                flow.particles_of_a_cell(),
            ),
            ("time".to_string(), flow.time),
            ("stretch".to_string(), stretch),
            ("short_step".to_string(), flow.short_step),
            ("scatter".to_string(), scatter(flow.particles)),
            ("least_strength_of_vortices".to_string(), least),
            (
                "critical_reynolds_number".to_string(),
                CRITICAL_REYNOLDS_NUMBER,
            ),
            (
                "predicted_critical_speed".to_string(),
                predicted_critical.unwrap_or(0.0),
            ),
            (
                "turns_a_second_at_unit_speed".to_string(),
                turns_a_second / denser,
            ),
            (
                "torque_of_a_slow_flow_at_unit_speed".to_string(),
                torque_of_a_slow_flow(gas, flow.radii),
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
    fn the_gas_of_kuhlthau_is_too_thin_for_vortices_and_one_twice_as_dense_is_not() {
        let fluid = Fluid::of(Gas::VariableHardSpheres);
        let walls = [1.0, 1.0];
        let thin = kuhlthau::radii(false);
        // A slow flow: the speed times the gap over the viscosity, less
        // the slip at the inner cylinder.
        let slow = reynolds_number(fluid, thin, 0.01, walls);
        let gap = thin[1] - thin[0];
        assert!(slow < 0.01 * gap / fluid.viscosity && slow > 0.92 * 0.01 * gap / fluid.viscosity);
        // Turned faster the gas is heated, and its Reynolds number does
        // not reach that of the vortices.
        let largest = (1..=40)
            .map(|k| reynolds_number(fluid, thin, 0.25 * k as f64, walls))
            .fold(0.0_f64, f64::max);
        assert!(largest > 86.0 && largest < 93.0, "{largest}");
        assert_eq!(
            speed_of(fluid, thin, walls, CRITICAL_REYNOLDS_NUMBER, [0.05, 10.0]),
            None
        );
        // In a gas twice as dense it does.
        let dense = settings().radii;
        assert_close(dense[0] / thin[0], DENSER, 1e-4);
        assert_close(dense[0] / dense[1], RADIUS_RATIO, 1e-4);
        let critical =
            speed_of(fluid, dense, walls, CRITICAL_REYNOLDS_NUMBER, [0.05, 5.0]).unwrap();
        assert!(critical > 1.5 && critical < 1.8, "{critical}");
        assert_close(
            reynolds_number(fluid, dense, critical, walls),
            CRITICAL_REYNOLDS_NUMBER,
            1e-6,
        );
        // A more viscous gas needs a higher speed.
        let more = speed_of(
            fluid.by_the_step(1.05, 1.05),
            dense,
            walls,
            CRITICAL_REYNOLDS_NUMBER,
            [0.05, 5.0],
        )
        .unwrap();
        assert!(more > 1.04 * critical && more < 1.12 * critical, "{more}");
    }

    #[test]
    fn the_critical_speed_is_where_the_squares_of_the_strengths_come_down_to_nothing() {
        // Strengths that go as the root of the speed above 1.5, and two
        // speeds without vortices.
        let speeds = [1.2, 1.4, 1.6, 1.8, 2.0];
        let strengths: Vec<f64> = speeds
            .iter()
            .map(|&speed: &f64| {
                if speed > 1.5 {
                    0.3 * (speed - 1.5).sqrt()
                } else {
                    0.004
                }
            })
            .collect();
        assert_close(
            critical_speed(&speeds, &strengths, 0.01).unwrap(),
            1.5,
            1e-12,
        );
        // One speed with vortices is not enough, and neither are
        // strengths that fall with the speed.
        assert_eq!(critical_speed(&speeds[..3], &strengths[..3], 0.01), None);
        assert_eq!(critical_speed(&[1.0, 2.0], &[0.2, 0.1], 0.01), None);
    }

    #[test]
    fn the_growth_rate_is_read_between_a_tenth_and_a_half_of_the_strength_in_the_end() {
        // A strength that grows as e^{0.02 t} from the scatter and then
        // stays at 0.2.
        let stretch = 25.0;
        let strength: Vec<f64> = (0..STRETCHES)
            .map(|k| (0.002 * (0.02 * (k as f64 + 0.5) * stretch).exp()).min(0.2))
            .collect();
        let run = Swirled {
            strength: vec![strength, vec![0.001; STRETCHES]],
            torque: vec![1.0; STRETCHES],
            along_the_axis: Vec::new(),
            tally: Tally::new(),
        };
        let (mode, in_the_end) = run.strongest();
        assert_eq!(mode, 0);
        assert_close(in_the_end, 0.2, 1e-12);
        assert_close(run.growth_rate(stretch).unwrap(), 0.02, 1e-12);
        // A run without growth has none.
        let still = Swirled {
            strength: vec![vec![0.002; STRETCHES]],
            torque: vec![1.0; STRETCHES],
            along_the_axis: Vec::new(),
            tally: Tally::new(),
        };
        assert_eq!(still.growth_rate(stretch), None);
    }

    #[test]
    fn a_run_that_ends_while_its_vortices_grow_is_not_long_enough() {
        let run = |strength: Vec<f64>| Swirled {
            strength: vec![strength],
            torque: vec![1.0; STRETCHES],
            along_the_axis: Vec::new(),
            tally: Tally::new(),
        };
        let least = 0.01;
        // Vortices that grow to the last stretch.
        let growing = run((0..STRETCHES)
            .map(|k| 0.05 * (k + 1) as f64 / STRETCHES as f64)
            .collect());
        assert!(growing.still_growing(least));
        // Vortices that came to their strength before the last quarter.
        let grown = run((0..STRETCHES)
            .map(|k| (0.1 * (k + 1) as f64 / STRETCHES as f64).min(0.05))
            .collect());
        assert!(!grown.still_growing(least));
        // The scatter of a run without vortices goes up and down, and is
        // not growth.
        let none = run((0..STRETCHES)
            .map(|k| if k + 1 == STRETCHES { 0.004 } else { 0.001 })
            .collect());
        assert!(!none.still_growing(least));
    }
}
