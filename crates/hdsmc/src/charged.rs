//! Charged particles, as a gas that a collision step can take.
//!
//! Two charged particles do not collide now and then: each turns the other
//! a little all the time, and so does every other particle of the cell. No
//! scheme of pairs can make that as it is. What the schemes of plasma
//! physics make in its place is this: a pair is kept together for a time
//! `ε`, and its relative velocity is turned once, by as much as the many
//! small turns of that time add up to. How much is said by one number,
//!
//! `s = Γ ε / g³`,
//!
//! where `g` is the relative speed of the pair and `Γ` says how strongly
//! the particles deflect one another. The mean of the cosine of the angle
//! that the relative velocity is turned by is `e^(-s)`, to the first order
//! in `s` at the least.
//!
//! Written as a gas, that is a gas whose pairs all collide at one rate,
//! `1 / ε` for a particle, and whose collisions turn the relative velocity
//! by an angle drawn for `s`. The rate does not depend on the relative
//! speed, as that of Maxwell molecules does not: the bound is exact and
//! no pair is turned down. Every collision step of this workspace takes
//! such a gas as it takes any other. Nanbu's scheme at a collision
//! fraction of one, where every particle is in one pair, is the scheme of
//! Takizuka and Abe and of Nanbu with the step `ε`.
//!
//! The gas of the time `ε` is not the plasma: it tends to it as `ε` goes
//! to zero, and `charged-particles.md` says how fast.
//!
//! How the angle is drawn is the [`Turn`] of the model.

use crate::gas::GasModel;
use crate::math;
use crate::random::Rng;
use crate::vector::{Vector, scale};

/// How the angle of a collision is drawn for the number `s`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Turn {
    /// As Takizuka and Abe draw it (J. Comput. Phys. 25, 205, 1977): the
    /// tangent of half the angle is normal, of the variance `s / 2`.
    TakizukaAbe,
    /// As Nanbu draws it (Phys. Rev. E 55, 4642, 1997): the cosine `μ` of
    /// the angle has the density `e^(A μ)`, with `A` set so that its mean
    /// is `e^(-s)`.
    Nanbu,
    /// One angle for one `s`, the one whose cosine is `1 - s`, and half a
    /// turn where `s` is above 2: nothing is drawn but the plane of the
    /// turn. The simplest of the laws of Bobylev and Nanbu (Phys. Rev. E
    /// 61, 4576, 2000).
    OneAngle,
    /// One angle for one `s`, the one that leaves `1 - 3 s` of the part of
    /// the stress that the pair carries: its cosine is the square root of
    /// `1 - 2 s`, and a quarter of a turn where `s` is above a half. It is
    /// not from a paper: `charged-particles.md` says where it comes from.
    ForTheStress,
}

/// Charged particles of one kind, or one pair of kinds, as the gas of a
/// time `ε`.
#[derive(Debug, Clone, PartialEq)]
pub struct ChargedParticles {
    rate: f64,
    strength: f64,
    turn: Turn,
}

impl ChargedParticles {
    /// The gas whose pairs collide at the rate `rate`, and whose collision
    /// turns a pair of the relative speed `g` as `s = strength / g³` says.
    ///
    /// For a plasma of the number density `n` that deflects with the
    /// strength `Γ` (so that a pair kept together for a time `t` has
    /// `s = Γ t / g³`), the gas of the time `ε` has `rate = 1 / (n ε)` and
    /// `strength = Γ ε`.
    ///
    /// # Panics
    ///
    /// If `rate` or `strength` is not a positive number.
    pub fn new(rate: f64, strength: f64, turn: Turn) -> Self {
        assert!(
            rate > 0.0 && rate.is_finite(),
            "the collision rate must be positive"
        );
        assert!(
            strength > 0.0 && strength.is_finite(),
            "the strength of the deflection must be positive"
        );
        Self {
            rate,
            strength,
            turn,
        }
    }

    /// The number `s` of a pair of the relative speed `g`.
    pub fn s(&self, relative_speed: f64) -> f64 {
        self.strength / (relative_speed * relative_speed * relative_speed)
    }
}

impl GasModel for ChargedParticles {
    fn collision_rate(&self, _relative_speed: f64) -> f64 {
        self.rate
    }

    fn bound(&self, _velocities: &[Vector]) -> f64 {
        self.rate
    }

    fn scatter(&self, relative_velocity: Vector, relative_speed: f64, rng: &mut Rng) -> Vector {
        if relative_speed == 0.0 {
            return relative_velocity;
        }
        let short_of_one = self.turn.one_less_the_cosine(self.s(relative_speed), rng);
        turned(relative_velocity, relative_speed, short_of_one, rng)
    }
}

impl Turn {
    /// One less the cosine of the angle of a collision, drawn for `s`: a
    /// number from 0 to 2. It is what is drawn, and not the cosine, so
    /// that a small angle keeps its digits.
    pub fn one_less_the_cosine(self, s: f64, rng: &mut Rng) -> f64 {
        match self {
            Turn::TakizukaAbe => {
                let delta = (0.5 * s).sqrt() * rng.normal();
                let square = delta * delta;
                2.0 * square / (1.0 + square)
            }
            Turn::Nanbu => {
                let a = concentration(s);
                if a < ISOTROPIC_BELOW {
                    return 2.0 * rng.uniform();
                }
                let u = rng.uniform();
                // ln(u + (1 - u) e^(-2A)) / A is the cosine less one.
                let inside = u + (1.0 - u) * math::exp(-2.0 * a);
                (-math::ln(inside) / a).clamp(0.0, 2.0)
            }
            Turn::OneAngle => s.min(2.0),
            // 1 - sqrt(1 - 2s), written so that a small s keeps its digits.
            Turn::ForTheStress => {
                let root = (1.0 - 2.0 * s).max(0.0).sqrt();
                (2.0 * s).min(1.0) / (1.0 + root)
            }
        }
    }

    /// What a collision leaves of the part of the stress that its pair
    /// carries: the mean of `(3 μ² - 1) / 2` over the cosine `μ` of the
    /// angle that is drawn for `s`. It is `1 - 3 s` to the first order in
    /// `s` for every law, and what comes after is what sets them apart.
    pub fn leaves_of_the_stress(self, s: f64) -> f64 {
        match self {
            Turn::TakizukaAbe => {
                // μ² = 1 - 4 δ² / (1 + δ²)², with δ normal: a sum over the
                // normal density, which a plain rule takes to the last
                // digit, since the density dies away at both ends.
                const POINTS: usize = 2000;
                const REACH: f64 = 9.0;
                let deviation = (0.5 * s).sqrt();
                let mut sum = 0.0;
                let mut weights = 0.0;
                for point in 0..POINTS {
                    let z = REACH * (2.0 * (point as f64 + 0.5) / POINTS as f64 - 1.0);
                    let weight = math::exp(-0.5 * z * z);
                    let square = deviation * deviation * z * z;
                    sum += weight * square / ((1.0 + square) * (1.0 + square));
                    weights += weight;
                }
                1.0 - 6.0 * sum / weights
            }
            Turn::Nanbu => {
                // The mean of μ² under e^(A μ) is 1 - 2 L / A, where L is
                // the mean of μ, here e^(-s).
                let a = concentration(s);
                if a < ISOTROPIC_BELOW {
                    0.0
                } else {
                    1.0 - 3.0 * math::exp(-s) / a
                }
            }
            Turn::OneAngle => {
                let cosine = 1.0 - s.min(2.0);
                1.5 * cosine * cosine - 0.5
            }
            Turn::ForTheStress => 1.0 - 3.0 * s.min(0.5),
        }
    }

    /// The name of the law in a result.
    pub fn label(self) -> &'static str {
        match self {
            Turn::TakizukaAbe => "the angle of Takizuka and Abe",
            Turn::Nanbu => "the angle of Nanbu",
            Turn::OneAngle => "one angle, of the cosine 1 - s",
            Turn::ForTheStress => "one angle, for the stress",
        }
    }
}

/// Below this `A` the density `e^(A μ)` is flat to the last digit.
const ISOTROPIC_BELOW: f64 = 1e-9;

/// The `A` of Nanbu's density `e^(A μ)` for the number `s`: the root of
/// `coth A - 1/A = e^(-s)`, by Newton's method. Zero where the density is
/// flat.
pub fn concentration(s: f64) -> f64 {
    let target = math::exp(-s);
    if target < ISOTROPIC_BELOW / 3.0 {
        return 0.0;
    }
    // Where A is large the left side is 1 - 1/A, and where it is small
    // A/3: each is a start within the reach of Newton's method.
    let mut a = if s < 1.0 {
        -1.0 / math::exp_m1(-s)
    } else {
        3.0 * target
    };
    for _ in 0..60 {
        let (value, slope) = langevin(a);
        let step = (value - target) / slope;
        a = (a - step).max(0.5 * a);
        if step.abs() <= 1e-14 * a {
            break;
        }
    }
    a
}

/// `coth A - 1/A` and its slope.
fn langevin(a: f64) -> (f64, f64) {
    if a < 1e-2 {
        let square = a * a;
        (
            a * (1.0 / 3.0 - square * (1.0 / 45.0 - square * 2.0 / 945.0)),
            1.0 / 3.0 - square * (1.0 / 15.0 - square * 2.0 / 189.0),
        )
    } else {
        let e = math::exp(-2.0 * a);
        let coth = (1.0 + e) / (1.0 - e);
        (
            coth - 1.0 / a,
            1.0 / (a * a) - 4.0 * e / ((1.0 - e) * (1.0 - e)),
        )
    }
}

/// The relative velocity turned by the angle whose cosine is one less
/// `short_of_one`, in a plane drawn uniformly about it.
fn turned(
    relative_velocity: Vector,
    relative_speed: f64,
    short_of_one: f64,
    rng: &mut Rng,
) -> Vector {
    let cosine = 1.0 - short_of_one;
    let sine = (short_of_one * (2.0 - short_of_one)).max(0.0).sqrt();

    // A direction uniform on the circle, with no sine or cosine taken.
    let (across, along) = loop {
        let u = 2.0 * rng.uniform() - 1.0;
        let v = 2.0 * rng.uniform() - 1.0;
        let square = u * u + v * v;
        if square > 0.0 && square < 1.0 {
            break ((u * u - v * v) / square, 2.0 * u * v / square);
        }
    };

    // Two directions at right angles to the relative velocity and to one
    // another: the first by a cross product with the axis that it is
    // farthest from.
    let n = scale(relative_velocity, 1.0 / relative_speed);
    let first = if n[0].abs() < 0.6 {
        [0.0, n[2], -n[1]]
    } else {
        [-n[2], 0.0, n[0]]
    };
    let length = (first[0] * first[0] + first[1] * first[1] + first[2] * first[2]).sqrt();
    let first = scale(first, 1.0 / length);
    let second = [
        n[1] * first[2] - n[2] * first[1],
        n[2] * first[0] - n[0] * first[2],
        n[0] * first[1] - n[1] * first[0],
    ];

    let mut after = [0.0; 3];
    for axis in 0..3 {
        after[axis] = relative_speed
            * (cosine * n[axis] + sine * (across * first[axis] + along * second[axis]));
    }
    after
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::vector::{dot, norm};

    const LAWS: [Turn; 4] = [
        Turn::TakizukaAbe,
        Turn::Nanbu,
        Turn::OneAngle,
        Turn::ForTheStress,
    ];

    #[test]
    fn the_concentration_is_the_root_of_its_equation() {
        for s in [1e-6, 1e-3, 0.03, 0.4, 1.0, 2.5, 6.0, 15.0] {
            let a = concentration(s);
            let (mean, _) = langevin(a);
            let wanted = math::exp(-s);
            assert!(
                (mean - wanted).abs() <= 1e-12 * wanted.max(1e-3),
                "s = {s}: A = {a} gives {mean}, not {wanted}"
            );
        }
        assert_eq!(concentration(40.0), 0.0);
    }

    #[test]
    fn a_collision_keeps_the_relative_speed_and_turns_by_the_angle_drawn() {
        let mut rng = Rng::new(3);
        for law in LAWS {
            let gas = ChargedParticles::new(1.0, 0.7, law);
            for _ in 0..2000 {
                let before = scale(rng.direction(), 0.2 + 3.0 * rng.uniform());
                let speed = norm(before);
                let after = gas.scatter(before, speed, &mut rng);
                assert!((norm(after) - speed).abs() < 1e-12 * speed);
                let cosine = dot(before, after) / (speed * speed);
                assert!((-1.0 - 1e-12..=1.0 + 1e-12).contains(&cosine));
                if law == Turn::OneAngle {
                    let wanted = 1.0 - gas.s(speed).min(2.0);
                    assert!((cosine - wanted).abs() < 1e-12);
                }
            }
        }
    }

    #[test]
    fn the_turn_is_as_likely_to_any_side() {
        // The part of the velocity after a collision that is across the
        // one before it has no mean, and its two halves the same size.
        let mut rng = Rng::new(5);
        let gas = ChargedParticles::new(1.0, 0.3, Turn::Nanbu);
        for before in [[0.0, 0.0, 1.0], [0.8, 0.0, 0.6], [-0.48, 0.64, 0.6]] {
            let draws = 200_000;
            let mut mean = [0.0; 3];
            for _ in 0..draws {
                let after = gas.scatter(before, 1.0, &mut rng);
                let along = dot(before, after);
                for axis in 0..3 {
                    mean[axis] += (after[axis] - along * before[axis]) / draws as f64;
                }
            }
            assert!(
                norm(mean) < 5e-3,
                "from {before:?} the turns lean by {mean:?}"
            );
        }
    }

    #[test]
    fn what_is_drawn_leaves_of_the_stress_what_the_formula_says() {
        let mut rng = Rng::new(7);
        for law in LAWS {
            for s in [0.02, 0.3, 0.8, 3.0] {
                let draws = 400_000;
                let mut stress = 0.0;
                let mut cosines = 0.0;
                for _ in 0..draws {
                    let cosine = 1.0 - law.one_less_the_cosine(s, &mut rng);
                    stress += (1.5 * cosine * cosine - 0.5) / draws as f64;
                    cosines += cosine / draws as f64;
                }
                let wanted = law.leaves_of_the_stress(s);
                assert!(
                    (stress - wanted).abs() < 4e-3,
                    "{law:?} at s = {s}: {stress} is drawn, {wanted} is the formula"
                );
                if law == Turn::Nanbu {
                    assert!((cosines - math::exp(-s)).abs() < 4e-3);
                }
            }
        }
    }

    #[test]
    fn every_law_leaves_one_less_three_s_of_the_stress_at_first() {
        // What sets the laws apart is the term in s²: 9 for the angle of
        // Takizuka and Abe, 9/2 for that of Nanbu, 3/2 for the one angle
        // of the cosine 1 - s, and none for the one made for the stress.
        let s = 1e-3;
        for (law, second) in LAWS.into_iter().zip([9.0, 4.5, 1.5, 0.0]) {
            let left = law.leaves_of_the_stress(s);
            let found = (left - (1.0 - 3.0 * s)) / (s * s);
            assert!(
                (found - second).abs() < 0.05,
                "{law:?}: the term in s² is {found}, not {second}"
            );
        }
    }
}
