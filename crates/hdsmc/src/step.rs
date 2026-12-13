//! The slot that a collision step fills in the solver.
//!
//! A collision step is given one cell, the gas, the time step and the random
//! numbers, and leaves the cell as it is after its collisions. H-DSMC fills
//! this slot ([`crate::HDsmc`]); any other scheme that is to be
//! compared with it fills the same one.

use std::error::Error;
use std::fmt;

use crate::gas::GasModel;
use crate::random::Rng;
use crate::vector::Vector;

/// One cell, as a collision step sees it.
#[derive(Debug)]
pub struct Cell<'a> {
    /// The velocities of the model particles of the cell. They are taken
    /// to be finite numbers: a collision step does not look.
    pub velocities: &'a mut [Vector],
    /// The number of real molecules in a unit of volume, of every gas
    /// together.
    pub number_density: f64,
    /// The gas that each particle is of, counted from 0, in a mixture
    /// ([`crate::gas::Mixture`]). Empty for one gas.
    pub gases: &'a [u8],
}

impl<'a> Cell<'a> {
    /// A cell of the given volume, in which every model particle stands for
    /// `molecules_per_particle` real molecules. The number density follows:
    /// `n = N × molecules_per_particle / volume`.
    ///
    /// # Panics
    ///
    /// If `volume` or `molecules_per_particle` is not a positive number.
    pub fn new(velocities: &'a mut [Vector], volume: f64, molecules_per_particle: f64) -> Self {
        assert!(
            volume > 0.0 && volume.is_finite(),
            "the volume must be positive"
        );
        assert!(
            molecules_per_particle > 0.0 && molecules_per_particle.is_finite(),
            "the molecules that a particle stands for must be positive"
        );
        let number_density = velocities.len() as f64 * molecules_per_particle / volume;
        Self {
            velocities,
            number_density,
            gases: &[],
        }
    }

    /// The same cell of a mixture: `gases[i]` is the gas that particle `i`
    /// is of.
    ///
    /// # Panics
    ///
    /// If there is not one gas for each particle.
    pub fn of_gases(self, gases: &'a [u8]) -> Self {
        assert_eq!(
            gases.len(),
            self.velocities.len(),
            "a mixture has one gas for each particle"
        );
        Self { gases, ..self }
    }
}

/// What a collision step did in one cell. Every number here is computed by
/// the step; none is an input.
///
/// The last four, `kin_paired`, `collisions_not_made`, `left_odd` and
/// `owed_let_go`, are counted only in a cell that has too few particles for
/// what the step asks of it. They are to be added up over the steps of a run,
/// which [`crate::Tally`] does: where they stay at nothing the cell is large
/// enough, and where they are counted often the step is not what its order
/// promises.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Report {
    /// The bound of the collision rate that the step used, `(σ_T c_r)_max`.
    pub bound: f64,
    /// The collision fraction, `ζ = n (σ_T c_r)_max Δt`.
    pub collision_fraction: f64,
    /// The pairs selected, dummy collisions among them.
    pub collisions: usize,
    /// The pairs that the acceptance test turned down.
    pub dummy_collisions: usize,
    /// The pairs whose collision rate was above the bound. A collision can
    /// leave a particle faster than any was when the bound was set; such a
    /// pair collides, as if its rate were the bound.
    pub above_the_bound: usize,
    /// The times that a round made one collision more, or one fewer, than
    /// its count, so that the group below it was asked for an even number
    /// of particles.
    pub evened: usize,
    /// The pairs of two particles that had met already in this step, taken
    /// for want of any other partner.
    pub kin_paired: usize,
    /// The collisions that the shares asked for and that the cell has too
    /// few particles to make, in the groups that they are to come from.
    pub collisions_not_made: usize,
    /// The times a group was asked for an odd number of particles and was
    /// left with one that its share has no place for: the round above had
    /// no collision to leave out that would make the number even, or the
    /// cell no room for one more. Above nothing, the upper groups hold too
    /// few particles to be filled as the step asks, and hold more than
    /// their shares for it.
    pub left_odd: usize,
    /// The particles that groups were owed, or had beyond their shares, and
    /// that are not carried to the next step: more than a cell carries.
    /// Above nothing, the groups are not filled as the step asks; the cell
    /// has too few particles for its number of groups.
    pub owed_let_go: f64,
    /// The particles that the step gave new velocities drawn from a gas
    /// in equilibrium, in the place of collisions. H-DSMC does not do
    /// this, nor do Bird's scheme and Nanbu's: it is counted by a scheme
    /// that does, the time relaxed method of the baselines.
    pub replaced: usize,
}

/// Why a collision step refused a cell.
#[derive(Debug, Clone, PartialEq)]
pub enum StepError {
    /// The time step is longer than the scheme can take in this cell.
    StepTooLong {
        /// The collision fraction of the cell.
        collision_fraction: f64,
        /// The largest that the scheme can take.
        longest_step: f64,
    },
    /// The collision fraction is not a number that a step can be made with:
    /// the number density, the bound or the time step is negative or not
    /// finite.
    NotANumber {
        /// The collision fraction of the cell.
        collision_fraction: f64,
    },
}

impl fmt::Display for StepError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::StepTooLong {
                collision_fraction,
                longest_step,
            } => write!(
                f,
                "the time step is too long: the collision fraction of the cell is \
                 {collision_fraction}, and the scheme takes {longest_step} at most"
            ),
            Self::NotANumber { collision_fraction } => write!(
                f,
                "the collision fraction of the cell is {collision_fraction}: the number \
                 density, the bound and the time step must be finite and not negative"
            ),
        }
    }
}

impl Error for StepError {}

/// A scheme for the collision step.
pub trait CollisionStep {
    /// What the scheme keeps for a cell from one step to the next, if it
    /// keeps anything. A solver holds one for each of its cells, begun with
    /// `Default`, and hands the cell's own to every step of that cell.
    type Memory: Default + Clone + fmt::Debug;

    /// Makes the collisions of one time step in one cell.
    ///
    /// A cell that is refused is left as it was, and so is its memory.
    fn collide<G: GasModel + ?Sized>(
        &mut self,
        cell: Cell<'_>,
        memory: &mut Self::Memory,
        time_step: f64,
        gas: &G,
        rng: &mut Rng,
    ) -> Result<Report, StepError>;
}
