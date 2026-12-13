//! The high-order direct simulation Monte Carlo method (H-DSMC).
//!
//! The method and its notation are those of the article
//! <https://pouyan.ai/publications/high-order-dsmc>, and every equation
//! number in this crate is the article's.
//!
//! The collision step is kept in the parts that the method itself has:
//!
//! - [`probabilities`]: the share of the particles that end a step in each
//!   group, for a collision fraction `ζ`;
//! - [`counts`]: the collisions that each round makes on average, from
//!   those shares, Eq. (29);
//! - [`rounds`]: the groups, the draws of a step, the choice of partners and
//!   the rule for dummy collisions, which together are the step itself,
//!   [`HDsmc`], and what a cell keeps from one step to the next, [`Carry`];
//! - [`side_by_side`]: the same step with the collisions of a round made
//!   at once on several processors, [`SideBySide`];
//! - [`at_once`]: the threads that share out the work of such a step, and
//!   the velocities of a cell as several threads hold them.
//! - [`gas`]: the collision of one pair, which belongs to the gas model;
//! - [`charged`]: charged particles as one more gas model, the gas that the
//!   schemes of plasma physics make of a plasma. It is beyond the article;
//! - [`tally`]: the reports of the steps of a run, added up, and whether
//!   its cells were large enough for its order, [`Tally`].
//!
//! [`step`] is the slot that a collision step fills in the solver, and
//! [`random`] and [`math`] make a seed give the same result on every
//! platform.
//!
//! [`planes`] and [`cylinders`] are the domains: a gas between two planes,
//! and a gas between two cylinders, followed along the radius alone or
//! along the radius and the axis. In both the particles move, meet the
//! walls, and collide cell by cell with whatever scheme fills that slot.
//! What the two share, the collisions of the cells and what is measured
//! of them, is in [`domain`].
//!
//! # Inputs, and what is computed from them
//!
//! | Input | Computed |
//! |---|---|
//! | The order `m`, or another table of probabilities | The longest step that it can take |
//! | The time step | The collision fraction `ζ` of each cell at each step |
//! | The gas model and its constants | The bound `(σ_T c_r)_max`, from the particles of the cell |
//! | The volume of the cell and the molecules that a particle stands for | The number density |
//! | The margin of the bound, 1 unless set | The shares of the groups and the collisions of each round |
//! | The seed | Every random draw |
//! | The memory of the cell, empty at its first step | What the cell carries to its next step |

pub mod at_once;
pub mod charged;
pub mod counts;
pub mod cylinders;
pub mod domain;
pub mod gas;
pub mod math;
pub mod mixture;
pub mod planes;
pub mod probabilities;
pub mod random;
pub mod rounds;
pub mod side_by_side;
pub mod step;
pub mod tally;
pub mod vector;

pub use rounds::{Carry, HDsmc};
pub use side_by_side::SideBySide;
pub use tally::Tally;
