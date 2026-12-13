//! What the tests of a flow share: the gases with their coefficients from
//! the theory, the length of a step, and what a time step does to a
//! coefficient.
//!
//! # Units
//!
//! The number density and the temperature of the gas at rest are one, and
//! the thermal speed is `√(kT/m)`. Every gas has one collision for each
//! molecule in a unit of time at rest, so time is in mean collision times,
//! and a length is in thermal speeds times that: the mean free path, the
//! mean speed over the collision rate, is `√(8/π)`, [`MEAN_FREE_PATH`].
//!
//! # The collision fraction of a step
//!
//! `ζ = n (σ_T c_r)_max Δt`. For Maxwell molecules the bound is the
//! collision rate itself, and `ζ = Δt` where the number density is one.
//! For the other gases the bound is set once for the whole flow, at a
//! relative speed of [`FASTEST`] thermal speeds of the hottest gas, so
//! that every cell takes the same step and none is refused. A step of
//! hard spheres at a given `ζ` is then some 3.7 times shorter than one of
//! Maxwell molecules, and one of the variable hard spheres 1.8 times:
//! many of their pairs are turned down.

use std::f64::consts::PI;

use hdsmc::gas::{GasModel, HardSpheres, MaxwellMolecules, VariableHardSpheres};
use hdsmc::math::pow;
use hdsmc::planes::{Density, Splitting};
use hdsmc::vector::Vector;
use serde::{Deserialize, Serialize};

use crate::exact::kept_by_the_particles_replaced;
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

/// The power of the temperature with which the viscosity of the variable
/// hard spheres rises: that of air (Bird, Molecular Gas Dynamics and the
/// Direct Simulation of Gas Flows, 1994, Table A1). The gas of Kuhlthau's
/// experiment, which Tests 9 and 11 take their cylinders from, was air.
pub const EXPONENT_OF_AIR: f64 = 0.77;

/// The gas of a flow.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum Gas {
    MaxwellMolecules,
    HardSpheres,
    /// The model of the article, with the exponent [`EXPONENT_OF_AIR`].
    VariableHardSpheres,
}

impl Gas {
    /// The name of the gas, as the article writes it.
    pub fn name(self) -> &'static str {
        match self {
            Self::MaxwellMolecules => "Maxwell molecules",
            Self::HardSpheres => "hard spheres",
            Self::VariableHardSpheres => "variable hard spheres",
        }
    }

    /// The cross-section of the hard spheres: `√π / 4`, which gives one
    /// collision for each molecule in a unit of time.
    pub fn cross_section_of_the_spheres() -> f64 {
        PI.sqrt() / 4.0
    }

    /// The collision rate of two variable hard spheres at the relative
    /// speed one, `σ_ref c_ref^(2ω-1)`: the rate is that times
    /// `c_r^(2-2ω)`, and the mean of it over the pairs of a gas at unit
    /// temperature is one, so that each molecule has one collision in a
    /// unit of time. The mean of `c_r^p` over the pairs is
    /// `2^p Γ((p+3)/2) / Γ(3/2)`.
    pub fn rate_of_the_variable_spheres() -> f64 {
        let power = 2.0 - 2.0 * EXPONENT_OF_AIR;
        libm::tgamma(1.5) / (pow(2.0, power) * libm::tgamma(0.5 * (power + 3.0)))
    }

    /// The power of the temperature with which the viscosity and the heat
    /// conduction of the gas rise.
    pub fn exponent(self) -> f64 {
        match self {
            Self::MaxwellMolecules => 1.0,
            Self::HardSpheres => 0.5,
            Self::VariableHardSpheres => EXPONENT_OF_AIR,
        }
    }

    /// The viscosity of the gas at unit temperature, by the theory of
    /// Chapman and Enskog.
    ///
    /// For Maxwell molecules the shear stress relaxes at half the collision
    /// rate, and the viscosity is the pressure over that: 2. For hard
    /// spheres it is `(5/16) √π / σ`, and the series. For the variable hard
    /// spheres the first term is `(15/8) √π 4^(ω-1/2) / Γ(9/2 - ω)` over
    /// their rate at the relative speed one, which is both of the others
    /// at the two ends of `ω`, and the series is [`series_between`].
    pub fn viscosity(self) -> f64 {
        match self {
            Self::MaxwellMolecules => 2.0,
            Self::HardSpheres => {
                SERIES_OF_THE_VISCOSITY * (5.0 / 16.0) * PI.sqrt()
                    / Self::cross_section_of_the_spheres()
            }
            Self::VariableHardSpheres => {
                series_between(SERIES_OF_THE_VISCOSITY, 202.0, 6.0) * Self::first_term()
            }
        }
    }

    /// The first term of the viscosity of the variable hard spheres.
    fn first_term() -> f64 {
        let omega = EXPONENT_OF_AIR;
        (15.0 / 8.0) * PI.sqrt() * pow(4.0, omega - 0.5)
            / (libm::tgamma(4.5 - omega) * Self::rate_of_the_variable_spheres())
    }

    /// The heat conduction of the gas at unit temperature.
    ///
    /// For Maxwell molecules the heat flux relaxes at a third of the
    /// collision rate, and the conduction is `5/2` of the pressure over
    /// that: 7.5. For hard spheres it is `(75/64) √π / σ`, and the series.
    /// For the variable hard spheres the first term is `15/4` of that of
    /// the viscosity.
    pub fn conduction(self) -> f64 {
        match self {
            Self::MaxwellMolecules => 7.5,
            Self::HardSpheres => {
                SERIES_OF_THE_CONDUCTION * (75.0 / 64.0) * PI.sqrt()
                    / Self::cross_section_of_the_spheres()
            }
            Self::VariableHardSpheres => {
                series_between(SERIES_OF_THE_CONDUCTION, 44.0, 2.0) * 3.75 * Self::first_term()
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
            Self::VariableHardSpheres => {
                let gas = VariableHardSpheres::new(
                    Self::rate_of_the_variable_spheres(),
                    1.0,
                    EXPONENT_OF_AIR,
                );
                let bound = gas.collision_rate(FASTEST * hottest.sqrt());
                Model::Variable { gas, bound }
            }
        }
    }
}

/// The factor by which the series of Chapman and Enskog raises a
/// coefficient of the variable hard spheres above its first term.
///
/// The second term of the series is known in closed form for molecules
/// whose collision rate goes as a power of the relative speed (Chapman
/// and Cowling, The Mathematical Theory of Non-Uniform Gases, Section
/// 10.31): with `s = 2ω - 1`, the viscosity is raised by
/// `3 (1 - s)² / (202 - 6 s)` and the heat conduction by
/// `(1 - s)² / (44 - 2 s)`. That is nothing for Maxwell molecules and
/// 3/202 and 1/44 for hard spheres, whose whole series gives a little
/// more, `of_hard_spheres`. The same share more is taken here: for air
/// the factor is 1.0034 for the viscosity and 1.0055 for the heat
/// conduction, and what the terms after the second would change in them
/// is a few parts in ten thousand.
pub fn series_between(of_hard_spheres: f64, a: f64, b: f64) -> f64 {
    let s = 2.0 * EXPONENT_OF_AIR - 1.0;
    1.0 + (of_hard_spheres - 1.0) * a * (1.0 - s) * (1.0 - s) / (a - b * s)
}

/// A gas with a bound of its collision rate that is the same in every cell
/// and at every step.
#[derive(Debug, Clone)]
pub enum Model {
    Maxwell(MaxwellMolecules),
    Spheres {
        gas: HardSpheres,
        bound: f64,
    },
    Variable {
        gas: VariableHardSpheres,
        bound: f64,
    },
}

impl Model {
    /// The bound of the collision rate, `(σ_T c_r)_max`.
    pub fn bound_of_the_flow(&self) -> f64 {
        match self {
            Self::Maxwell(gas) => gas.bound(&[]),
            Self::Spheres { bound, .. } | Self::Variable { bound, .. } => *bound,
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
            Self::Variable { gas, .. } => gas.collision_rate(relative_speed),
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

/// [`coefficient_by_the_step`] for a method whose collision step leaves
/// of a flux what the collision fraction `zeta` of the step says as well
/// as its length `x` in relaxation times: the time relaxed method
/// ([`Method::leaves_at`]). For the other methods it is the same number.
pub fn coefficient_at(method: Method, x: f64, zeta: f64) -> f64 {
    let left = method.leaves_at(x, zeta);
    0.5 * x * (1.0 + left) / (1.0 - left)
}

/// [`coefficient_at`] for the viscosity in cells of `particles`
/// particles each. The particles that the time relaxed method replaces
/// keep their momentum together, and with it a share of the stress of
/// the cell that the scheme itself would take away
/// ([`kept_by_the_particles_replaced`]). The other methods change the
/// velocities two particles at a time and keep nothing so: for them it
/// is the same number.
pub fn viscosity_in_cells(method: Method, x: f64, zeta: f64, particles: f64) -> f64 {
    let kept = match method {
        Method::TimeRelaxed(order) => kept_by_the_particles_replaced(order, zeta, particles),
        _ => return coefficient_at(method, x, zeta),
    };
    let left = method.leaves_at(x, zeta) + kept;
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
        .map(|_| {
            // Every run of the case is taken, also after one that was
            // refused: the runs after it are those of the next case.
            let of_the_case: Vec<Result<R, String>> = made.by_ref().take(seeds.len()).collect();
            of_the_case.into_iter().collect()
        })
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

    #[test]
    fn a_run_that_is_refused_leaves_the_other_cases_their_own_runs() {
        // The first run of the second case is refused: the case is, and
        // the cases after it have the runs that are theirs.
        let made = runs_of_every_case(4, &[10, 11, 12], |case, seed| {
            if case == 1 && seed == 10 {
                Err("refused".to_string())
            } else {
                Ok((case, seed))
            }
        });
        assert_eq!(made.len(), 4);
        assert_eq!(made[0], Ok(vec![(0, 10), (0, 11), (0, 12)]));
        assert_eq!(made[1], Err("refused".to_string()));
        assert_eq!(made[2], Ok(vec![(2, 10), (2, 11), (2, 12)]));
        assert_eq!(made[3], Ok(vec![(3, 10), (3, 11), (3, 12)]));
    }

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
    fn the_variable_hard_spheres_are_between_the_other_two() {
        // One collision for each molecule in a unit of time: the mean of
        // the rate over the pairs of a gas at rest, whose relative speeds
        // are those of a gas at twice the temperature. By the rule of
        // Simpson over the speeds, with the density 4π c² e^{-c²/4} / (4π)^{3/2}.
        let rate = Gas::rate_of_the_variable_spheres();
        let power = 2.0 - 2.0 * EXPONENT_OF_AIR;
        let (steps, to) = (4000, 40.0);
        let mean: f64 = (0..=steps)
            .map(|i| {
                let c = to * i as f64 / steps as f64;
                let weight = if i == 0 || i == steps {
                    1.0
                } else if i % 2 == 1 {
                    4.0
                } else {
                    2.0
                };
                let density = 4.0 * PI * c * c * (-c * c / 4.0).exp() / (4.0 * PI).powf(1.5);
                weight * density * rate * c.powf(power)
            })
            .sum::<f64>()
            * to
            / steps as f64
            / 3.0;
        assert_close(mean, 1.0, 1e-9);

        let gas = Gas::VariableHardSpheres;
        assert_close(gas.exponent(), 0.77, 0.0);
        // Less viscous than Maxwell molecules and more than hard spheres,
        // at one collision rate.
        assert_close(gas.viscosity(), 1.5935, 2e-4);
        assert!(gas.viscosity() < Gas::MaxwellMolecules.viscosity());
        assert!(gas.viscosity() > Gas::HardSpheres.viscosity());
        // The series: 1.0034 and 1.0055, and a Prandtl number between 2/3
        // and that of hard spheres.
        assert_close(
            series_between(SERIES_OF_THE_VISCOSITY, 202.0, 6.0),
            1.003_448,
            1e-6,
        );
        assert_close(
            series_between(SERIES_OF_THE_CONDUCTION, 44.0, 2.0),
            1.005_470,
            1e-6,
        );
        assert_close(gas.prandtl(), 2.0 / 3.0 * 1.003_448 / 1.005_470, 1e-6);
        assert!(gas.prandtl() < 2.0 / 3.0 && gas.prandtl() > Gas::HardSpheres.prandtl());

        // The bound of the flow, and the length of a step.
        let model = gas.model(1.0);
        assert_close(model.bound(&[]), rate * 8.0_f64.powf(power), 1e-12);
        assert_close(model.collision_rate(2.0), rate * 2.0_f64.powf(power), 1e-12);
        assert_close(model.time_step(1.0), 0.5455, 2e-4);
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
    fn the_time_relaxed_method_is_more_viscous_in_cells_of_few_particles() {
        // The first order at ζ = 0.1, a stress of Maxwell molecules: the
        // scheme leaves 0.94789 of it, and in a cell of 500 the particles
        // replaced keep 0.002 more.
        let first = Method::TimeRelaxed(1);
        assert_close(coefficient_at(first, 0.05, 0.1), 0.93452, 1e-5);
        assert_close(viscosity_in_cells(first, 0.05, 0.1, 500.0), 0.97282, 1e-5);
        // By 2/(N ζ) of itself or so, and by nothing in a cell of a
        // million.
        let raised = |particles: f64| {
            viscosity_in_cells(first, 0.05, 0.1, particles) / coefficient_at(first, 0.05, 0.1) - 1.0
        };
        assert_close(raised(500.0), 2.0 / (500.0 * 0.1), 2e-3);
        assert_close(raised(1e6), 0.0, 3e-5);
        // Where a step replaces less than one particle of a cell, the
        // one is left as it is: the scheme with nothing put in
        // equilibrium.
        let third = Method::TimeRelaxed(3);
        let replaced = (1.0 - (-0.1_f64).exp()).powi(4);
        let left = third.leaves_at(0.05, 0.1) + replaced;
        assert_close(
            viscosity_in_cells(third, 0.05, 0.1, 500.0),
            0.025 * (1.0 + left) / (1.0 - left),
            1e-14,
        );
        // The other methods are as they are, to the last digit.
        for method in [
            Method::Bird,
            Method::Nanbu,
            Method::HDsmc(2),
            Method::HDsmc(3),
            Method::ExactWeights,
        ] {
            assert_eq!(
                viscosity_in_cells(method, 0.15, 0.3, 40.0),
                coefficient_by_the_step(method, 0.15)
            );
        }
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
