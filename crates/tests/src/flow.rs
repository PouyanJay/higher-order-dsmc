//! What the tests of a gas between two planes share: the two gases with
//! their coefficients from the theory, the length of a step, and what a
//! time step does to a coefficient.
//!
//! # Units
//!
//! The number density and the temperature of the gas at rest are one, and
//! the thermal speed is `√(kT/m)`. Both gases have one collision for each
//! molecule in a unit of time at rest, so time is in mean collision times,
//! and a length is in thermal speeds times that: the mean free path, the
//! mean speed over the collision rate, is `√(8/π)`, [`MEAN_FREE_PATH`].
//!
//! # The collision fraction of a step
//!
//! `ζ = n (σ_T c_r)_max Δt`. For Maxwell molecules the bound is the
//! collision rate itself, and `ζ = Δt` where the number density is one.
//! For hard spheres the bound is set once for the whole flow, at a
//! relative speed of [`FASTEST`] thermal speeds of the hottest gas, so
//! that every cell takes the same step and none is refused. A step of
//! hard spheres at a given `ζ` is then some 3.7 times shorter than one of
//! Maxwell molecules: most of its pairs are turned down.

use std::f64::consts::PI;

use hdsmc::gas::{GasModel, HardSpheres, MaxwellMolecules};
use hdsmc::planes::{Density, Splitting};
use hdsmc::vector::Vector;
use serde::{Deserialize, Serialize};

use crate::method::Method;

/// The mean free path of both gases at rest, `√(8/π)`.
pub const MEAN_FREE_PATH: f64 = 1.595_769_121_605_731;

/// The relative speed at which the bound of hard spheres is set, in
/// thermal speeds of the hottest gas of the flow. Fewer than one pair in
/// ten million is faster.
pub const FASTEST: f64 = 8.0;

/// The number density that the collision step of a cell is given: that of
/// the particles which the cell holds at the step, less one (Section 11 of
/// the build plan, item 3). The pairs of a step then go as `N (N - 1)`,
/// which has the right mean in a cell whose particles come and go.
pub const DENSITY: Density = Density::LessOne;

/// The room that a method is to have in a flow: it is run at a collision
/// fraction only if its longest step is this many times longer. The
/// collision fraction of a flow is that of its mean number density, and
/// the densest cell must be within the longest step too.
pub const ROOM_FOR_THE_DENSEST_CELL: f64 = 1.2;

/// The factors by which the infinite series of Chapman and Enskog raises
/// the viscosity and the heat conduction of hard spheres above their first
/// terms.
const SERIES_OF_THE_VISCOSITY: f64 = 1.016_034;
const SERIES_OF_THE_CONDUCTION: f64 = 1.025_218;

/// The gas of a flow.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum Gas {
    MaxwellMolecules,
    HardSpheres,
}

impl Gas {
    /// The name of the gas, as the article writes it.
    pub fn name(self) -> &'static str {
        match self {
            Self::MaxwellMolecules => "Maxwell molecules",
            Self::HardSpheres => "hard spheres",
        }
    }

    /// The cross-section of the hard spheres: `√π / 4`, which gives one
    /// collision for each molecule in a unit of time.
    pub fn cross_section_of_the_spheres() -> f64 {
        PI.sqrt() / 4.0
    }

    /// The power of the temperature with which the viscosity and the heat
    /// conduction of the gas rise.
    pub fn exponent(self) -> f64 {
        match self {
            Self::MaxwellMolecules => 1.0,
            Self::HardSpheres => 0.5,
        }
    }

    /// The viscosity of the gas at unit temperature, by the theory of
    /// Chapman and Enskog.
    ///
    /// For Maxwell molecules the shear stress relaxes at half the collision
    /// rate, and the viscosity is the pressure over that: 2. For hard
    /// spheres it is `(5/16) √π / σ`, and the series.
    pub fn viscosity(self) -> f64 {
        match self {
            Self::MaxwellMolecules => 2.0,
            Self::HardSpheres => {
                SERIES_OF_THE_VISCOSITY * (5.0 / 16.0) * PI.sqrt()
                    / Self::cross_section_of_the_spheres()
            }
        }
    }

    /// The heat conduction of the gas at unit temperature.
    ///
    /// For Maxwell molecules the heat flux relaxes at a third of the
    /// collision rate, and the conduction is `5/2` of the pressure over
    /// that: 7.5. For hard spheres it is `(75/64) √π / σ`, and the series.
    pub fn conduction(self) -> f64 {
        match self {
            Self::MaxwellMolecules => 7.5,
            Self::HardSpheres => {
                SERIES_OF_THE_CONDUCTION * (75.0 / 64.0) * PI.sqrt()
                    / Self::cross_section_of_the_spheres()
            }
        }
    }

    /// The Prandtl number: `5/2` of the viscosity over the heat conduction.
    pub fn prandtl(self) -> f64 {
        2.5 * self.viscosity() / self.conduction()
    }

    /// The time in which the shear stress relaxes, at unit temperature and
    /// number density: the viscosity over the pressure.
    pub fn time_of_the_stress(self) -> f64 {
        self.viscosity()
    }

    /// The time in which the heat flux relaxes: the heat conduction over
    /// `5/2` of the pressure.
    pub fn time_of_the_heat_flux(self) -> f64 {
        self.conduction() / 2.5
    }

    /// The gas as the collision step is given it, in a flow whose hottest
    /// gas is at the temperature `hottest`.
    pub fn model(self, hottest: f64) -> Model {
        match self {
            Self::MaxwellMolecules => Model::Maxwell(MaxwellMolecules::new(1.0)),
            Self::HardSpheres => {
                let cross_section = Self::cross_section_of_the_spheres();
                Model::Spheres {
                    gas: HardSpheres::new(cross_section),
                    bound: cross_section * FASTEST * hottest.sqrt(),
                }
            }
        }
    }
}

/// A gas with a bound of its collision rate that is the same in every cell
/// and at every step.
#[derive(Debug, Clone)]
pub enum Model {
    Maxwell(MaxwellMolecules),
    Spheres { gas: HardSpheres, bound: f64 },
}

impl Model {
    /// The bound of the collision rate, `(σ_T c_r)_max`.
    pub fn bound_of_the_flow(&self) -> f64 {
        match self {
            Self::Maxwell(gas) => gas.bound(&[]),
            Self::Spheres { bound, .. } => *bound,
        }
    }

    /// The time step that has the collision fraction `zeta` where the
    /// number density is one.
    pub fn time_step(&self, zeta: f64) -> f64 {
        zeta / self.bound_of_the_flow()
    }
}

impl GasModel for Model {
    fn collision_rate(&self, relative_speed: f64) -> f64 {
        match self {
            Self::Maxwell(gas) => gas.collision_rate(relative_speed),
            Self::Spheres { gas, .. } => gas.collision_rate(relative_speed),
        }
    }

    fn bound(&self, _velocities: &[Vector]) -> f64 {
        self.bound_of_the_flow()
    }
}

/// How the free flight and the collisions of a time step take their turns,
/// as a request writes it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum Turns {
    /// The flight of the whole step, and then its collisions.
    InTurn,
    /// Strang's splitting: half the flight on either side of the
    /// collisions.
    Strang,
}

impl Turns {
    pub fn splitting(self) -> Splitting {
        match self {
            Self::InTurn => Splitting::InTurn,
            Self::Strang => Splitting::Strang,
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::InTurn => "flight and collisions in turn",
            Self::Strang => "Strang's splitting",
        }
    }
}

/// What a method makes of a coefficient of transport, over what the gas
/// has, when its time step is `x` relaxation times of the flux of that
/// coefficient: of the shear stress for the viscosity, of the heat flux
/// for the heat conduction.
///
/// In a time step the gradient makes the flux anew for the time `Δt`, and
/// the collision step then leaves the share `r` of all of it, Eq. (34).
/// In a steady flow the flux after the collisions is therefore
/// `G Δt r / (1 - r)` and before them `G Δt / (1 - r)`, with `G` what the
/// gradient makes in a unit of time, and what crosses a plane in the step
/// is the mean of the two. The exact flux is `G τ`, and so the
/// coefficient is off by the factor
///
/// ```text
/// (x / 2) (1 + r) / (1 - r),      x = Δt / τ.
/// ```
///
/// With `r = e^{-x}`, a collision step with no error of its own, this is
/// `1 + x²/12`: the error of taking flight and collisions in turn, which
/// for hard spheres is the `16/(75π) (c₀Δt/λ)²` of Hadjiconstantinou
/// (2000). With `r = 1 - x`, Nanbu's scheme, it is `1 - x/2`, and with
/// the second order `1 + x²/4` to its first term.
pub fn coefficient_by_the_step(method: Method, x: f64) -> f64 {
    let left = method.leaves(x);
    0.5 * x * (1.0 + left) / (1.0 - left)
}

/// Makes every run of every case, side by side: `run` is given the place
/// of the case among `cases` and the seed. For each case, its runs in the
/// order of the seeds, or why one of them could not be made: a collision
/// step refused a cell (Section 9 of the build plan: a step that is too
/// long for a cell is not cut short and not split).
pub fn runs_of_every_case<R: Send>(
    cases: usize,
    seeds: &[u64],
    run: impl Fn(usize, u64) -> Result<R, String> + Sync,
) -> Vec<Result<Vec<R>, String>> {
    let jobs: Vec<(usize, u64)> = (0..cases)
        .flat_map(|case| seeds.iter().map(move |&seed| (case, seed)))
        .collect();
    let mut made = crate::parallel::map(&jobs, |&(case, seed)| run(case, seed)).into_iter();
    (0..cases)
        .map(|_| made.by_ref().take(seeds.len()).collect())
        .collect()
}

/// The notes of a result on the methods that are not in it: those that
/// have no room at a step in a flow, and those that a run refused.
pub fn notes_on_what_is_left_out(
    without_room: &[(Method, f64)],
    refused: &[(Method, f64, String)],
) -> Vec<String> {
    let mut notes = Vec::new();
    for (method, zeta) in without_room {
        notes.push(format!(
            "{} is left out at a step of {zeta}: in a flow the collision fraction is that of the \
             mean number density, and the longest step of a method, {}, must be {} times that, \
             to have room for the densest cell.",
            method.label(),
            method.longest_step().unwrap_or(f64::INFINITY),
            ROOM_FOR_THE_DENSEST_CELL,
        ));
    }
    for (method, zeta, why) in refused {
        notes.push(format!(
            "{} is left out at a step of {zeta}: a run was refused ({why}).",
            method.label()
        ));
    }
    notes
}

/// The slope of the straight line that fits `ys` against `xs` best, by
/// least squares.
pub fn slope(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    let mean_x = xs.iter().sum::<f64>() / n;
    let mean_y = ys.iter().sum::<f64>() / n;
    let above: f64 = xs
        .iter()
        .zip(ys)
        .map(|(x, y)| (x - mean_x) * (y - mean_y))
        .sum();
    let below: f64 = xs.iter().map(|x| (x - mean_x) * (x - mean_x)).sum();
    above / below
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
    fn both_gases_have_one_collision_in_a_unit_of_time_and_one_mean_free_path() {
        // Hard spheres: each molecule collides n σ √2 c̄ times in a unit of
        // time, with c̄ = √(8/π) the mean speed.
        let rate = Gas::cross_section_of_the_spheres() * 2.0_f64.sqrt() * (8.0 / PI).sqrt();
        assert_close(rate, 1.0, 1e-14);
        assert_close(MEAN_FREE_PATH, (8.0 / PI).sqrt(), 1e-15);
        assert_close(
            1.0 / (2.0_f64.sqrt() * Gas::cross_section_of_the_spheres()),
            MEAN_FREE_PATH,
            1e-14,
        );
    }

    #[test]
    fn the_coefficients_are_those_of_the_theory() {
        assert_close(Gas::MaxwellMolecules.prandtl(), 2.0 / 3.0, 1e-15);
        // Hard spheres: μ = 1.016034 × 1.25 and κ = 1.025218 × 4.6875.
        assert_close(Gas::HardSpheres.viscosity(), 1.270_042_5, 1e-7);
        assert_close(Gas::HardSpheres.conduction(), 4.805_709, 1e-6);
        assert_close(Gas::HardSpheres.prandtl(), 0.6607, 1e-4);
        assert_close(Gas::MaxwellMolecules.time_of_the_heat_flux(), 3.0, 1e-15);
    }

    #[test]
    fn the_bound_of_hard_spheres_is_the_same_everywhere() {
        let model = Gas::HardSpheres.model(1.44);
        let bound = Gas::cross_section_of_the_spheres() * 8.0 * 1.2;
        assert_close(model.bound(&[[9.0; 3], [-9.0; 3]]), bound, 1e-14);
        assert_close(model.bound(&[]), bound, 1e-14);
        assert_close(model.time_step(0.5), 0.5 / bound, 1e-14);
        assert_close(
            model.collision_rate(2.0),
            2.0 * Gas::cross_section_of_the_spheres(),
            1e-14,
        );
        // Maxwell molecules: the step is the collision fraction.
        assert_close(Gas::MaxwellMolecules.model(9.0).time_step(0.3), 0.3, 0.0);
    }

    #[test]
    fn a_step_changes_a_coefficient_as_its_series_says() {
        let x: f64 = 0.15;
        // No error of the collision step: 1 + x²/12 - x⁴/720.
        assert_close(
            coefficient_by_the_step(Method::Bird, x),
            1.0 + x * x / 12.0 - x.powi(4) / 720.0,
            1e-9,
        );
        // Nanbu's scheme: 1 - x/2 exactly.
        assert_close(
            coefficient_by_the_step(Method::Nanbu, x),
            1.0 - 0.5 * x,
            1e-14,
        );
        // The second order: 1 + x² / (2 (2 - x)) exactly.
        assert_close(
            coefficient_by_the_step(Method::HDsmc(2), x),
            1.0 + x * x / (2.0 * (2.0 - x)),
            1e-14,
        );
        // The third order is as Bird's scheme to the second power of x, and
        // below it by x³/24 after that.
        assert_close(
            coefficient_by_the_step(Method::HDsmc(3), x) - coefficient_by_the_step(Method::Bird, x),
            -x.powi(3) / 24.0,
            2e-5,
        );
        // Hadjiconstantinou's coefficient for hard spheres, to its first
        // term: with c₀ = √2 and λ = 1/(√2 σ), the step in relaxation times
        // of the first term of the viscosity is (8 / 5√π) c₀Δt/λ.
        let step: f64 = 0.01;
        let x = step / ((5.0 / 16.0) * PI.sqrt() / Gas::cross_section_of_the_spheres());
        let c0_step_over_path = 2.0_f64.sqrt() * step / MEAN_FREE_PATH;
        assert_close(
            (coefficient_by_the_step(Method::Bird, x) - 1.0)
                / (c0_step_over_path * c0_step_over_path),
            16.0 / (75.0 * PI),
            1e-6,
        );
    }

    #[test]
    fn the_slope_of_a_straight_line_is_found() {
        let xs = [0.0, 1.0, 2.0, 5.0];
        let ys = xs.map(|x| 3.0 - 0.25 * x);
        assert_close(slope(&xs, &ys), -0.25, 1e-14);
    }
}
