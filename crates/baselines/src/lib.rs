//! The collision steps that H-DSMC is compared with: Bird's DSMC and
//! Nanbu's scheme.
//!
//! Both are named as the article names them,
//! <https://pouyan.ai/publications/high-order-dsmc>, Section 3:
//!
//! - [`Nanbu`]: the first order scheme of Eq. (7), in the form that
//!   Babovsky gave it. The pairs of a step are chosen so that no particle
//!   is in two of them, and a particle collides once in a step at the most.
//!   It takes a collision fraction of 1 at the most.
//! - [`Bird`]: the no time counter scheme. The pairs of a step are picked
//!   one after another from all the particles of the cell, so a particle
//!   may be picked again and collide twice or more in one step. It takes a
//!   step of any length.
//!
//! And a third that is Bird's scheme made another way:
//!
//! - [`BirdInBatches`]: Bird's scheme with its collisions made on several
//!   processors. The pairs of a step are sorted into batches of which no
//!   particle is in two pairs, and the pairs of a batch are made at once.
//!   It is there so that the step of H-DSMC that is made on several
//!   processors is timed against the best that Bird's scheme does on
//!   them, and not against Bird's scheme on one.
//!
//! And one that is not in the article, for the steps beyond it:
//!
//! - [`TimeRelaxed`]: the time relaxed Monte Carlo method of Pareschi and
//!   Russo, the nearest relative of H-DSMC. It has the exact weights of
//!   the groups up to its order, and puts a gas in equilibrium in the
//!   place of all the groups above. It takes a step of any length
//!   ([`time_relaxed`]).
//!
//! Each fills the slot that the H-DSMC step fills in the solver,
//! [`hdsmc::step::CollisionStep`], so that a test names its collision step
//! and nothing else changes. They depend on the solver, and the solver does
//! not know them.
//!
//! # What they share with H-DSMC, and what they do not
//!
//! A comparison is of the schemes alone, so everything else is the same:
//! the gas models, the bound `(σ_T c_r)_max` that the gas model gives, the
//! collision fraction `ζ = n (σ_T c_r)_max Δt`, the acceptance test (a pair
//! collides if `α (σ_T c_r)_max < σ_T c_r`, with `α` uniform in `[0, 1)`),
//! and the random numbers.
//!
//! Every scheme selects `N ζ / 2` pairs in a step, Eq. (33), dummy
//! collisions among them, so two schemes at the same step have done the
//! same work.
//!
//! The collision step itself is written here a second time and shares no
//! code with that of H-DSMC, not even the collision of one pair. Nanbu's
//! scheme is H-DSMC of order 1, and the two are to agree: that is a check
//! on both, and it is one only as long as neither leans on the other.
//!
//! # A number of pairs that is not whole
//!
//! `N ζ / 2` is seldom a whole number. The part of a pair that is left over
//! is kept with the cell, in its [`Remainder`], and added to what is due at
//! the next step, as Bird's programs do. A cell begins with a random part
//! of a pair, so that its first step makes the right number on average too.

mod bird;
mod bird_in_batches;
mod nanbu;
mod pairs;
pub mod time_relaxed;

pub use bird::Bird;
pub use bird_in_batches::BirdInBatches;
pub use nanbu::Nanbu;
pub use pairs::Remainder;
pub use time_relaxed::TimeRelaxed;
