//! What the two schemes share: the collision fraction of a cell, the
//! number of pairs of a step, and the collision of one pair.

use hdsmc::gas::GasModel;
use hdsmc::random::Rng;
use hdsmc::step::{Report, StepError};
use hdsmc::vector::{Vector, add, norm, scale, sub};

/// A step as long as the scheme takes is taken, and a rate at the bound is
/// not counted as above it, to within this share.
pub(crate) const ROUNDING: f64 = 1e-12;

/// What a cell keeps from one step of a baseline to the next: the part of a
/// pair that the last step was due and did not make.
///
/// A solver holds one for each cell. A new one is empty, and the first step
/// of its cell begins it at a random part of a pair.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Remainder {
    part: Option<f64>,
}

impl Remainder {
    /// The part of a pair that is left over, in `[0, 1)`. Nothing before
    /// the first step of the cell.
    pub fn part(&self) -> Option<f64> {
        self.part
    }
}

/// The margin of a bound, checked.
pub(crate) fn checked_margin(margin: f64) -> f64 {
    assert!(
        margin >= 1.0 && margin.is_finite(),
        "the margin of the bound must be at least 1"
    );
    margin
}

/// The bound and the collision fraction of a cell, in the report that the
/// step will fill in. The step is refused if the collision fraction is not
/// a number that a step can be made with, or is above `longest_step`.
pub(crate) fn begin<G: GasModel + ?Sized>(
    velocities: &[Vector],
    number_density: f64,
    time_step: f64,
    gas: &G,
    bound_margin: f64,
    longest_step: f64,
) -> Result<Report, StepError> {
    let bound = bound_margin * gas.bound(velocities);
    let collision_fraction = number_density * bound * time_step;
    if !(collision_fraction.is_finite() && collision_fraction >= 0.0) {
        return Err(StepError::NotANumber { collision_fraction });
    }
    if collision_fraction > longest_step * (1.0 + ROUNDING) {
        return Err(StepError::StepTooLong {
            collision_fraction,
            longest_step,
        });
    }
    Ok(Report {
        bound,
        collision_fraction,
        ..Report::default()
    })
}

/// The pairs that a step selects: the whole part of `N ζ / 2` and what the
/// cell has left over, Eq. (33). The rest is left over for the next step.
pub(crate) fn pairs_of_a_step(
    particles: usize,
    collision_fraction: f64,
    memory: &mut Remainder,
    rng: &mut Rng,
) -> usize {
    let left_over = match memory.part {
        Some(part) => part,
        // The first step of the cell.
        None => rng.uniform(),
    };
    let due = 0.5 * particles as f64 * collision_fraction + left_over;
    let pairs = due.floor();
    memory.part = Some(due - pairs);
    pairs as usize
}

/// Puts one pair to the acceptance test and, if it holds, lets the two
/// collide: the velocity of their centre of mass is kept, and their
/// relative velocity is turned as the gas model says.
pub(crate) fn collide_a_pair<G: GasModel + ?Sized>(
    velocities: &mut [Vector],
    first: usize,
    second: usize,
    gas: &G,
    rng: &mut Rng,
    report: &mut Report,
) {
    let relative = sub(velocities[first], velocities[second]);
    let relative_speed = norm(relative);
    let rate = gas.collision_rate(relative_speed);

    // The test: α (σ_T c_r)_max < σ_T c_r. At the bound and above it the
    // test holds whatever α is, and none is drawn.
    let collides = if rate >= report.bound {
        // A collision earlier in the step can leave a particle faster than
        // any was when the bound was set.
        if rate > report.bound * (1.0 + ROUNDING) {
            report.above_the_bound += 1;
        }
        true
    } else {
        rng.uniform() * report.bound < rate
    };
    report.collisions += 1;
    if !collides {
        report.dummy_collisions += 1;
        return;
    }

    let turned = gas.scatter(relative, relative_speed, rng);
    let centre_of_mass = scale(add(velocities[first], velocities[second]), 0.5);
    velocities[first] = add(centre_of_mass, scale(turned, 0.5));
    velocities[second] = sub(centre_of_mass, scale(turned, 0.5));
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_pairs_of_the_steps_add_up_to_what_is_due() {
        // 7 particles at ζ = 0.3: 1.05 pairs a step.
        let mut rng = Rng::new(1);
        let mut memory = Remainder::default();
        assert_eq!(memory.part(), None);
        let mut pairs = 0;
        for step in 1..=1000 {
            let made = pairs_of_a_step(7, 0.3, &mut memory, &mut rng);
            // One or two, and never far from what is due.
            assert!(made == 1 || made == 2);
            pairs += made;
            let part = memory.part().unwrap();
            assert!((0.0..1.0).contains(&part));
            assert!((pairs as f64 - 1.05 * step as f64).abs() < 1.0);
        }
    }

    #[test]
    fn a_cell_begins_at_a_random_part_of_a_pair() {
        // Half a pair is due at every step. Half of the new cells make it
        // at their first step and half do not.
        let mut rng = Rng::new(2);
        let cells = 100_000;
        let mut made = 0;
        let mut parts = 0.0;
        for _ in 0..cells {
            let mut memory = Remainder::default();
            made += pairs_of_a_step(10, 0.1, &mut memory, &mut rng);
            parts += memory.part().unwrap();
        }
        // Four standard deviations of the mean of that many coins.
        let scatter = 4.0 * (0.25 / cells as f64).sqrt();
        assert!((made as f64 / cells as f64 - 0.5).abs() < scatter);
        assert!((parts / cells as f64 - 0.5).abs() < scatter);
    }
}
