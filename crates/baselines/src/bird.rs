//! Bird's DSMC: the no time counter scheme.

use hdsmc::gas::GasModel;
use hdsmc::random::Rng;
use hdsmc::step::{Cell, CollisionStep, Report, StepError};

use crate::pairs::{Remainder, begin, checked_margin, collide_a_pair, pairs_of_a_step};

/// Bird's DSMC, the no time counter scheme: the `N ζ / 2` pairs of a step
/// are picked one after another, each from all the particles of the cell.
/// A particle may be picked again, and then collides with the velocity
/// that its last collision left it.
///
/// It takes a step of any length.
///
/// The number of pairs is the `N ζ / 2` of the article, Eq. (33), the same
/// as for every scheme it is compared with, and the bound is the one that
/// the gas model gives for the cell as the step finds it. Bird's own
/// programs differ from this in two things that are not of the scheme:
/// they count `N (N - 1)` or `N` times a mean of `N` where this counts
/// `N²`, and they keep the largest rate met so far as the bound.
#[derive(Debug, Clone)]
pub struct Bird {
    bound_margin: f64,
}

impl Bird {
    /// Bird's scheme, with the bound as the gas model gives it.
    pub fn new() -> Self {
        Self { bound_margin: 1.0 }
    }

    /// Multiplies the bound that the gas model gives by `margin`, which is 1
    /// unless set here: the same margin as that of the H-DSMC step it is
    /// compared with, so that the two take the same collision fraction.
    ///
    /// # Panics
    ///
    /// If `margin` is below 1 or not finite.
    pub fn with_bound_margin(mut self, margin: f64) -> Self {
        self.bound_margin = checked_margin(margin);
        self
    }
}

impl Default for Bird {
    fn default() -> Self {
        Self::new()
    }
}

impl CollisionStep for Bird {
    type Memory = Remainder;

    fn collide<G: GasModel + ?Sized>(
        &mut self,
        cell: Cell<'_>,
        memory: &mut Remainder,
        time_step: f64,
        gas: &G,
        rng: &mut Rng,
    ) -> Result<Report, StepError> {
        let Cell {
            velocities,
            number_density,
        } = cell;
        let particles = velocities.len();

        let mut report = begin(
            velocities,
            number_density,
            time_step,
            gas,
            self.bound_margin,
            f64::INFINITY,
        )?;
        if particles < 2 || report.collision_fraction == 0.0 {
            return Ok(report);
        }

        let pairs = pairs_of_a_step(particles, report.collision_fraction, memory, rng);
        for _ in 0..pairs {
            // Two particles of the cell that are not the same one, every
            // such two as likely.
            let first = rng.below(particles as u64) as usize;
            let mut second = rng.below(particles as u64 - 1) as usize;
            if second >= first {
                second += 1;
            }
            collide_a_pair(velocities, first, second, gas, rng, &mut report);
        }

        Ok(report)
    }
}
