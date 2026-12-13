//! The tally of a run: what its collision steps reported, added up, and
//! whether its cells were large enough for what was asked of them.
//!
//! A cell can be too small for its order, as the opening of
//! [`crate::rounds`] says. The step does not refuse such a cell. In a flow a
//! cell may hold a few particles at one step and many at the next, and one
//! thin cell is no reason to stop a run. It counts instead, in its
//! [`Report`]: the partners that had met, the odd numbers left odd, the
//! collisions not made, and the particles owed that were let go. One report
//! says little, and a cell too small may take hundreds of steps to its
//! first count, so the reports of a run are added up here and judged
//! together.
//!
//! # Two checks
//!
//! Before a run, [`check_particles`] compares the particles of a cell with
//! the fewest that the order has room in, [`fewest_particles`]. That is a
//! warning and no more: the number holds at the longest step of the order,
//! a shorter step takes more, and a cell with fewer may still be right to
//! all that can be measured.
//!
//! After a run, or during it, [`Tally::check`] is the judge. It takes what
//! was counted as a share of the collisions. Measured on one step of
//! Maxwell molecules, each at the longest step of its order:
//!
//! | Order, particles | Counted in a thousand collisions | The step is out by |
//! |---|---|---|
//! | 6, in 300 | 0.009 | nothing seen (`6e-5` looked for) |
//! | 5, in 100 | 0.07 | `1e-4` at the most |
//! | 4, in 30 | 0.5 | `1e-4` at the most |
//! | 4, in 20 | 2 | `1e-4` at the most |
//! | 3, in 7 | 4 | `6e-4` |
//! | 4, in 8 to 10 | 11 to 24 | `2e-4` to `1e-3` |
//! | 2, in 3 | 500 to 1000 | 0.1 |
//!
//! Up to one in a thousand, [`MOST_COUNTED_IN_A_THOUSAND`], the step is
//! right to a part in ten thousand, and a run is taken to have had cells
//! large enough. The line is drawn on the safe side: a run just above it
//! may be right all the same, and none below it was found to be out by
//! more than that.

use std::error::Error;
use std::fmt;

use crate::step::Report;

/// A run whose cells were large enough for it has counted this many of
/// every thousand collisions at the most: partners that had met, odd
/// numbers left odd, collisions not made, and particles owed that were let
/// go, all together.
pub const MOST_COUNTED_IN_A_THOUSAND: f64 = 1.0;

/// The fewest particles of a cell in which H-DSMC of the given order has
/// room at its longest step: from this number on, a cell reports nothing of
/// what a cell too small is known by, at its first step as at any other.
///
/// These are measured, over a million steps or more (400 000 for the sixth
/// order), and are given for the orders 1 to 6. For any other order there
/// is no number. A step inside the longest takes more particles: third
/// order at half its longest step, 12 where this says 8.
///
/// The first order needs the two particles of a pair. At its longest step
/// every particle is to collide, and a cell of an odd number then leaves
/// one out and counts it, whatever its size.
pub fn fewest_particles(order: usize) -> Option<usize> {
    match order {
        1 => Some(2),
        2 => Some(4),
        3 => Some(8),
        4 => Some(36),
        5 => Some(275),
        6 => Some(1500),
        _ => None,
    }
}

/// Before a run: whether cells of this many particles, on average, are as
/// many as the order has room in, [`fewest_particles`].
///
/// An error here is a warning. It says that the cells are likely to be too
/// small, and the tally of the run will say whether they were. An order
/// that has no measured number is let through.
pub fn check_particles(order: usize, particles_of_a_cell: f64) -> Result<(), TooFewParticles> {
    match fewest_particles(order) {
        Some(fewest) if particles_of_a_cell < fewest as f64 => Err(TooFewParticles {
            order,
            particles_of_a_cell,
            fewest,
        }),
        _ => Ok(()),
    }
}

/// The cells of a run hold fewer particles than its order has room in.
#[derive(Debug, Clone, PartialEq)]
pub struct TooFewParticles {
    /// The order of the method.
    pub order: usize,
    /// The particles of a cell, on average.
    pub particles_of_a_cell: f64,
    /// The fewest that the order has room in at its longest step.
    pub fewest: usize,
}

impl fmt::Display for TooFewParticles {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "cells of {} particles are few for order {}: it has room from {} particles at its \
             longest step, and takes more inside it. The tally of the run will say whether the \
             cells were too small",
            self.particles_of_a_cell, self.order, self.fewest
        )
    }
}

impl Error for TooFewParticles {}

/// The reports of many collision steps, added up: of one cell over its
/// steps, of the cells of a domain, or of a whole run.
///
/// The numbers are those of [`Report`], and 64 bits wide on every platform,
/// so that a long run in a browser adds up as it does on a laptop.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Tally {
    /// The reports added up: one for each step of each cell.
    pub steps: u64,
    /// The pairs selected, dummy collisions among them.
    pub collisions: u64,
    /// The pairs that the acceptance test turned down.
    pub dummy_collisions: u64,
    /// The pairs whose collision rate was above the bound.
    pub above_the_bound: u64,
    /// The times that a round made one collision more, or one fewer, so
    /// that the group below it was asked for an even number of particles.
    pub evened: u64,
    /// The pairs of two particles that had met already in their step.
    pub kin_paired: u64,
    /// The collisions that the cells had too few particles to make.
    pub collisions_not_made: u64,
    /// The times an odd number could not be made even.
    pub left_odd: u64,
    /// The particles that groups were owed, or had beyond their shares,
    /// and that were not carried to the next step.
    pub owed_let_go: f64,
    /// The particles that were given velocities drawn from a gas in
    /// equilibrium, by a scheme that does so.
    pub replaced: u64,
}

impl Tally {
    /// A tally with nothing added.
    pub fn new() -> Self {
        Self::default()
    }

    /// Adds the report of one step of one cell.
    pub fn add(&mut self, report: &Report) {
        self.steps += 1;
        self.collisions += report.collisions as u64;
        self.dummy_collisions += report.dummy_collisions as u64;
        self.above_the_bound += report.above_the_bound as u64;
        self.evened += report.evened as u64;
        self.kin_paired += report.kin_paired as u64;
        self.collisions_not_made += report.collisions_not_made as u64;
        self.left_odd += report.left_odd as u64;
        self.owed_let_go += report.owed_let_go;
        self.replaced += report.replaced as u64;
    }

    /// Adds another tally: that of another cell, or of another part of the
    /// run.
    pub fn add_tally(&mut self, other: &Tally) {
        self.steps += other.steps;
        self.collisions += other.collisions;
        self.dummy_collisions += other.dummy_collisions;
        self.above_the_bound += other.above_the_bound;
        self.evened += other.evened;
        self.kin_paired += other.kin_paired;
        self.collisions_not_made += other.collisions_not_made;
        self.left_odd += other.left_odd;
        self.owed_let_go += other.owed_let_go;
        self.replaced += other.replaced;
    }

    /// All that the steps counted of what a cell too small is known by:
    /// the partners that had met, the odd numbers left odd, the collisions
    /// not made, and the particles owed that were let go.
    pub fn counted(&self) -> f64 {
        (self.kin_paired + self.left_odd + self.collisions_not_made) as f64 + self.owed_let_go
    }

    /// [`counted`](Self::counted) for every thousand collisions that the
    /// steps were asked for: the ones made and the ones not made. Nothing,
    /// if they were asked for none.
    pub fn counted_in_a_thousand(&self) -> f64 {
        let asked = self.collisions + self.collisions_not_made;
        if asked == 0 {
            0.0
        } else {
            1000.0 * self.counted() / asked as f64
        }
    }

    /// Whether the cells were large enough for what was asked of them: no
    /// more than [`MOST_COUNTED_IN_A_THOUSAND`] was counted in a thousand
    /// collisions.
    pub fn check(&self) -> Result<(), CellsTooSmall> {
        let counted_in_a_thousand = self.counted_in_a_thousand();
        if counted_in_a_thousand <= MOST_COUNTED_IN_A_THOUSAND {
            Ok(())
        } else {
            Err(CellsTooSmall {
                counted_in_a_thousand,
                tally: self.clone(),
            })
        }
    }
}

/// The cells of a run were too small for what its steps asked of them, and
/// its result is not what the order promises.
#[derive(Debug, Clone, PartialEq)]
pub struct CellsTooSmall {
    /// What was counted in every thousand collisions.
    pub counted_in_a_thousand: f64,
    /// The tally that was judged.
    pub tally: Tally,
}

impl fmt::Display for CellsTooSmall {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let tally = &self.tally;
        write!(
            f,
            "the cells were too small for their steps: {:.3} was counted in every thousand \
             collisions, and {} is the most that leaves a step right. In {} steps of cells and \
             {} collisions: {} pairs of particles that had met, {} odd numbers left odd, {} \
             collisions not made, {} particles owed and let go",
            self.counted_in_a_thousand,
            MOST_COUNTED_IN_A_THOUSAND,
            tally.steps,
            tally.collisions,
            tally.kin_paired,
            tally.left_odd,
            tally.collisions_not_made,
            tally.owed_let_go
        )
    }
}

impl Error for CellsTooSmall {}
