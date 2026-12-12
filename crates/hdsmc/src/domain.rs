//! What the domains share: how a time step takes its turns, the number
//! density that a cell is given, the collisions of every cell, and the
//! moments of the gas in each cell.
//!
//! A domain holds the particles, moves them and sorts them into its cells.
//! What is here does not know the shape of a domain: a cell is a run of
//! particles and a volume.

use std::error::Error;
use std::fmt;

use crate::gas::GasModel;
use crate::random::Rng;
use crate::step::{Cell, CollisionStep, StepError};
use crate::tally::Tally;
use crate::vector::{Vector, dot};

/// How the free flight and the collisions of a time step take their turns.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Splitting {
    /// The particles move for the whole step, and then collide: of the
    /// first order in the time step.
    InTurn,
    /// Strang's splitting: the particles move for half the step, collide
    /// for the whole of it, and move for the other half. Of the second
    /// order in the time step.
    Strang,
}

/// The number density that the collision step of a cell is given.
///
/// With `N` particles in the cell, each standing for `w` molecules, in a
/// cell of the volume `V`:
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Density {
    /// `N w / V`: the particles that the cell holds at this step. The
    /// pairs of a step then go as `N²`, and where `N` scatters from step
    /// to step the gas collides too often, by a share `1/N`.
    OfTheStep,
    /// `(N - 1) w / V`: the pairs go as `N (N - 1)`, which has the right
    /// mean. The collision fraction of a cell still scatters with `N`.
    LessOne,
    /// `N̄ w / V`, with `N̄` the mean of the particles that the cell held
    /// at the steps before this one, the latest of them counting most: a
    /// step counts `1/steps` and each step before it less by the factor
    /// `1 - 1/steps`. At the first step `N̄` is the share of all the
    /// particles that the volume of the cell is of the domain. The pairs
    /// go as `N N̄`, and the collision fraction of a cell does not scatter.
    Averaged {
        /// The number of steps that the mean looks back over.
        steps: f64,
    },
}

/// A collision step refused a cell of the domain.
///
/// The cells before it have collided and the cells after it have not: the
/// run is to be stopped.
#[derive(Debug, Clone, PartialEq)]
pub struct Refused {
    /// The cell, in the order of the cells of the domain.
    pub cell: usize,
    /// The particles in it.
    pub particles: usize,
    /// Why it was refused.
    pub why: StepError,
}

impl fmt::Display for Refused {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "cell {} of the domain, with {} particles: {}",
            self.cell, self.particles, self.why
        )
    }
}

impl Error for Refused {}

/// The particles of a domain in the order of their cells: the velocities,
/// and where those of each cell begin, with the end of the last cell after
/// them.
pub(crate) struct Sorted<'a> {
    pub velocities: &'a mut [Vector],
    /// The gas of each particle, in a mixture. Empty for one gas.
    pub gases: &'a [u8],
    pub starts: &'a [usize],
}

/// The collisions of the cells of a domain: what the scheme keeps for each
/// cell, the number density that a cell is given, and what the collision
/// steps reported.
#[derive(Debug, Clone)]
pub(crate) struct Collisions<M> {
    memories: Vec<M>,
    /// The mean number of particles of each cell, for [`Density::Averaged`].
    mean_particles: Vec<f64>,
    density: Density,
    pub tally: Tally,
}

impl<M: Default + Clone> Collisions<M> {
    pub fn new(cells: usize) -> Self {
        Self {
            memories: vec![M::default(); cells],
            mean_particles: Vec::new(),
            density: Density::OfTheStep,
            tally: Tally::new(),
        }
    }

    /// # Panics
    ///
    /// If the mean of [`Density::Averaged`] looks back over less than one
    /// step.
    pub fn set_density(&mut self, density: Density) {
        if let Density::Averaged { steps } = density {
            assert!(
                steps >= 1.0 && steps.is_finite(),
                "the mean must look back over one step or more"
            );
        }
        self.density = density;
    }

    /// The collisions of the time `time_step` in every cell. A model
    /// particle of the cell `k` is `per_volume(k)` molecules in a unit of
    /// volume: the molecules that it stands for, over the volume of the
    /// cell.
    pub fn collide<S, G>(
        &mut self,
        sorted: Sorted<'_>,
        per_volume: impl Fn(usize) -> f64,
        scheme: &mut S,
        gas: &G,
        time_step: f64,
        rng: &mut Rng,
    ) -> Result<(), Refused>
    where
        S: CollisionStep<Memory = M>,
        G: GasModel + ?Sized,
    {
        let cells = self.memories.len();
        if self.mean_particles.is_empty() {
            let all = sorted.velocities.len() as f64;
            let volumes: f64 = (0..cells).map(|cell| 1.0 / per_volume(cell)).sum();
            self.mean_particles = (0..cells)
                .map(|cell| all / (per_volume(cell) * volumes))
                .collect();
        }
        for cell in 0..cells {
            let (from, to) = (sorted.starts[cell], sorted.starts[cell + 1]);
            let particles = to - from;
            let number_density = per_volume(cell)
                * match self.density {
                    Density::OfTheStep => particles as f64,
                    Density::LessOne => particles.saturating_sub(1) as f64,
                    Density::Averaged { .. } => self.mean_particles[cell],
                };
            let report = scheme
                .collide(
                    Cell {
                        velocities: &mut sorted.velocities[from..to],
                        number_density,
                        gases: if sorted.gases.is_empty() {
                            &[]
                        } else {
                            &sorted.gases[from..to]
                        },
                    },
                    &mut self.memories[cell],
                    time_step,
                    gas,
                    rng,
                )
                .map_err(|why| Refused {
                    cell,
                    particles,
                    why,
                })?;
            self.tally.add(&report);
            if let Density::Averaged { steps } = self.density {
                // After the step: the mean that a step is given is of the
                // steps before it.
                self.mean_particles[cell] += (particles as f64 - self.mean_particles[cell]) / steps;
            }
        }
        Ok(())
    }
}

/// The sums over the particles of a cell that the moments are made from.
/// The first axis of a velocity is the one that the cells are cut along:
/// x between two planes, the radius between two cylinders.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub(crate) struct Sums {
    particles: f64,
    /// `Σ v`.
    first: Vector,
    /// `Σ v₁ v`, which has the three squares along the first axis and the
    /// two products with it.
    with_first: Vector,
    /// `Σ v₂²` and `Σ v₃²`.
    squares: [f64; 2],
    /// `Σ v₁ v²`.
    third: f64,
}

impl Sums {
    pub fn add(&mut self, velocity: Vector) {
        self.particles += 1.0;
        for axis in 0..3 {
            self.first[axis] += velocity[axis];
            self.with_first[axis] += velocity[0] * velocity[axis];
        }
        self.squares[0] += velocity[1] * velocity[1];
        self.squares[1] += velocity[2] * velocity[2];
        self.third += velocity[0] * dot(velocity, velocity);
    }
}

/// The moments of the gas in each cell, from the particles of one moment
/// or of many added up: a time average of a steady flow, or an average
/// over runs.
///
/// A moment of a cell is taken from the sums over all that was added, so
/// the mean velocity of a cell is that of all its samples together. The
/// first axis of a velocity is the one that the cells are cut along: x
/// between two planes, the radius between two cylinders.
///
/// In a mixture a profile is of one gas, or of all the particles whatever
/// their gas. The mass of a molecule is not in it: a temperature is the
/// mean square of a component of the velocity, `kT/m`, and a stress and a
/// heat flux are those of molecules of the mass one.
#[derive(Debug, Clone, PartialEq)]
pub struct Profile {
    /// Molecules for each unit of volume, for each model particle of a
    /// cell.
    scales: Vec<f64>,
    samples: u64,
    sums: Vec<Sums>,
}

impl Profile {
    /// A profile with nothing in it, of cells in which a model particle is
    /// `scales[cell]` molecules in a unit of volume.
    pub(crate) fn new(scales: Vec<f64>) -> Self {
        Self {
            sums: vec![Sums::default(); scales.len()],
            samples: 0,
            scales,
        }
    }

    /// Counts one more time that the particles were added.
    pub(crate) fn count_a_sample(&mut self) {
        self.samples += 1;
    }

    /// Adds a particle of the given cell.
    pub(crate) fn add_particle(&mut self, cell: usize, velocity: Vector) {
        self.sums[cell].add(velocity);
    }

    /// The number of cells.
    pub fn cells(&self) -> usize {
        self.sums.len()
    }

    /// The number of times that the particles were added.
    pub fn samples(&self) -> u64 {
        self.samples
    }

    /// Adds another profile of the same domain to this one.
    ///
    /// # Panics
    ///
    /// If the two are not of the same domain.
    pub fn add(&mut self, other: &Profile) {
        assert!(
            self.scales == other.scales,
            "the profiles are of different domains"
        );
        self.samples += other.samples;
        for (sums, more) in self.sums.iter_mut().zip(&other.sums) {
            sums.particles += more.particles;
            sums.third += more.third;
            for axis in 0..3 {
                sums.first[axis] += more.first[axis];
                sums.with_first[axis] += more.with_first[axis];
            }
            sums.squares[0] += more.squares[0];
            sums.squares[1] += more.squares[1];
        }
    }

    /// The model particles that the cell held, added up over the samples.
    pub fn particles(&self, cell: usize) -> f64 {
        self.sums[cell].particles
    }

    /// The number density of the cell.
    pub fn number_density(&self, cell: usize) -> f64 {
        self.scales[cell] * self.sums[cell].particles / self.samples as f64
    }

    /// The mean velocity of the gas in the cell.
    pub fn velocity(&self, cell: usize) -> Vector {
        let sums = &self.sums[cell];
        sums.first.map(|sum| sum / sums.particles)
    }

    /// The temperature along each axis: the mean square of that component
    /// of the velocity, relative to the gas of the cell.
    pub fn temperatures(&self, cell: usize) -> Vector {
        let sums = &self.sums[cell];
        let mean = self.velocity(cell);
        let squares = [sums.with_first[0], sums.squares[0], sums.squares[1]];
        [0, 1, 2].map(|axis| squares[axis] / sums.particles - mean[axis] * mean[axis])
    }

    /// The temperature: the mean of the three.
    pub fn temperature(&self, cell: usize) -> f64 {
        let [first, second, third] = self.temperatures(cell);
        (first + second + third) / 3.0
    }

    /// The shear stress `P₁₂ = n ⟨c₁ c₂⟩`: the momentum along the second
    /// axis that the molecules carry across a surface of the cell, towards
    /// larger values of the first, in a unit of time, relative to the gas
    /// of the cell. `P_xy` between two planes, and `P_rθ` between two
    /// cylinders.
    pub fn shear_stress(&self, cell: usize) -> f64 {
        let sums = &self.sums[cell];
        let mean = self.velocity(cell);
        self.number_density(cell) * (sums.with_first[1] / sums.particles - mean[0] * mean[1])
    }

    /// The heat flux along the first axis, `q₁ = n ⟨c₁ c²⟩ / 2`, relative
    /// to the gas of the cell.
    pub fn heat_flux(&self, cell: usize) -> f64 {
        let sums = &self.sums[cell];
        let mean = self.velocity(cell);
        let with_first = sums.with_first.map(|sum| sum / sums.particles);
        let square = (sums.with_first[0] + sums.squares[0] + sums.squares[1]) / sums.particles;
        // ⟨c₁ c²⟩ with c = v - u, written out in the moments of v.
        let third = sums.third / sums.particles - 2.0 * dot(mean, with_first) - mean[0] * square
            + 2.0 * mean[0] * dot(mean, mean);
        0.5 * self.number_density(cell) * third
    }
}
