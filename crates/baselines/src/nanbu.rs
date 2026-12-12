//! Nanbu's scheme: the first order scheme of Eq. (7), in Babovsky's form.

use hdsmc::gas::GasModel;
use hdsmc::mixture::Bounds;
use hdsmc::random::Rng;
use hdsmc::step::{Cell, CollisionStep, Report, StepError};

use crate::pairs::{OfGases, Remainder, begin, checked_margin, collide_a_pair, pairs_of_a_step};

/// Nanbu's scheme, in the form that Babovsky gave it: the `N ζ / 2` pairs
/// of a step are chosen so that no particle is in two of them. A particle
/// collides once in a step at the most, and a share `ζ` of the particles is
/// selected.
///
/// It is the first order scheme of Eq. (7) of the article, and H-DSMC of
/// order 1. It takes a collision fraction of 1 at the most, where every
/// particle is selected.
///
/// In a mixture the pairs are drawn with the largest bound of the cell,
/// and a pair is selected with the probability `K_st / K_max` of its two
/// gases: the pairs selected are those of a bound for each pair of gases.
/// The two particles of a pair that is not selected are not drawn again
/// in the step, so that every gas keeps its share among the ones not yet
/// drawn.
#[derive(Debug, Clone)]
pub struct Nanbu {
    bound_margin: f64,
    /// The bounds of the pairs of gases of the cell at hand. Kept only to
    /// save the making of it.
    bounds: Bounds,
    /// The particles of the cell at hand, by their place in it, in the
    /// order in which they are drawn. Kept only to save the making of it.
    drawn: Vec<u32>,
}

impl Nanbu {
    /// The longest step that the scheme takes, as a collision fraction.
    pub const LONGEST_STEP: f64 = 1.0;

    /// Nanbu's scheme, with the bound as the gas model gives it.
    pub fn new() -> Self {
        Self {
            bound_margin: 1.0,
            bounds: Bounds::default(),
            drawn: Vec::new(),
        }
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

impl Default for Nanbu {
    fn default() -> Self {
        Self::new()
    }
}

impl CollisionStep for Nanbu {
    type Memory = Remainder;

    fn collide<G: GasModel + ?Sized>(
        &mut self,
        cell: Cell<'_>,
        memory: &mut Remainder,
        time_step: f64,
        gas: &G,
        rng: &mut Rng,
    ) -> Result<Report, StepError> {
        assert!(
            u32::try_from(cell.velocities.len()).is_ok(),
            "a cell holds 2^32 - 1 particles at most"
        );

        let mut report = begin(
            &cell,
            time_step,
            gas,
            self.bound_margin,
            Self::LONGEST_STEP,
            &mut self.bounds,
        )?;
        let Cell {
            velocities, gases, ..
        } = cell;
        let particles = velocities.len();
        if particles < 2 || report.collision_fraction == 0.0 {
            return Ok(report);
        }

        // The pairs that are due, and the ones that the cell has particles
        // for. A pair that it has none for is not owed to the next step.
        let due = pairs_of_a_step(particles, report.collision_fraction, memory, rng);
        let pairs = due.min(particles / 2);
        report.collisions_not_made = due - pairs;

        // The particles of the pairs are drawn one after another from the
        // ones not yet drawn, each as likely: no particle is drawn twice.
        self.drawn.clear();
        self.drawn.extend(0..particles as u32);
        for pair in 0..pairs {
            for at in [2 * pair, 2 * pair + 1] {
                let from = at + rng.below((particles - at) as u64) as usize;
                self.drawn.swap(at, from);
            }
            let first = self.drawn[2 * pair] as usize;
            let second = self.drawn[2 * pair + 1] as usize;
            let of_gases = OfGases {
                gases,
                bounds: &self.bounds,
            };
            collide_a_pair(velocities, of_gases, first, second, gas, rng, &mut report);
        }

        Ok(report)
    }
}
