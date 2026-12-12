//! The collision models of one gas.
//!
//! A model gives three things: the collision rate of a pair, `σ_T c_r`, an
//! upper bound of it over the pairs of a cell, and the relative velocity of
//! a pair after it has collided. The bound is the `μ` of the article: it sets
//! the collision fraction, and the pairs that fall short of it are the dummy
//! collisions.
//!
//! The three models here scatter isotropically, as the VHS model of the
//! article does: a collision keeps the velocity of the centre of mass of the
//! pair and turns their relative velocity to a direction uniform on the
//! sphere. They differ in how the rate depends on the relative speed `c_r`:
//!
//! | Model | `σ_T c_r` |
//! |---|---|
//! | [`MaxwellMolecules`] | constant |
//! | [`HardSpheres`] | `σ_T c_r`, with a constant `σ_T` |
//! | [`VariableHardSpheres`] | `σ_ref c_ref^(2ω-1) c_r^(2-2ω)` |
//!
//! Units are the caller's: a rate times a number density times a time must
//! be a pure number.

use crate::math;
use crate::random::Rng;
use crate::vector::{Vector, norm, scale, sub};

/// A collision model of one gas.
pub trait GasModel: Sync {
    /// The collision rate `σ_T c_r` of a pair at the relative speed `c_r`.
    fn collision_rate(&self, relative_speed: f64) -> f64;

    /// An upper bound of the collision rate over every pair of the cell,
    /// `(σ_T c_r)_max`.
    fn bound(&self, velocities: &[Vector]) -> f64;

    /// The relative velocity of a pair after its collision, given the one
    /// before it and its length. Isotropic unless a model says otherwise.
    fn scatter(&self, relative_velocity: Vector, relative_speed: f64, rng: &mut Rng) -> Vector {
        let _ = relative_velocity;
        scale(rng.direction(), relative_speed)
    }

    /// How many gases the model is of. One, unless it is a mixture.
    fn gases(&self) -> usize {
        1
    }

    /// The collision rate `σ_T c_r` of a particle of the gas `first` with
    /// one of the gas `second`, at the relative speed `c_r`.
    fn rate_between(&self, first: usize, second: usize, relative_speed: f64) -> f64 {
        let _ = (first, second);
        self.collision_rate(relative_speed)
    }

    /// An upper bound of the collision rate over the pairs of the cell, for
    /// each pair of gases: `bounds[first * gases + second]`, the same both
    /// ways round. `gases_of[i]` is the gas that particle `i` is of.
    fn bounds_between(&self, velocities: &[Vector], gases_of: &[u8], bounds: &mut Vec<f64>) {
        let _ = gases_of;
        bounds.clear();
        bounds.push(self.bound(velocities));
    }

    /// The share of the relative velocity of a pair that a particle of the
    /// gas `first` has about their centre of mass: the mass of `second`
    /// over the two masses together. A half, for two of one gas.
    fn share_between(&self, first: usize, second: usize) -> f64 {
        let _ = (first, second);
        0.5
    }

    /// The relative velocity of a particle of the gas `first` and one of
    /// the gas `second` after their collision.
    fn scatter_between(
        &self,
        first: usize,
        second: usize,
        relative_velocity: Vector,
        relative_speed: f64,
        rng: &mut Rng,
    ) -> Vector {
        let _ = (first, second);
        self.scatter(relative_velocity, relative_speed, rng)
    }
}

/// A mixture of gases: each has its mass, and each pair of gases its own
/// collision model.
///
/// The models of the pairs are of one kind, `G`. Their collision rate must
/// not fall as the relative speed grows, as that of none of the models of
/// this module does: the bound of a pair of gases is its rate at the
/// largest relative speed that a pair of them can have in the cell.
///
/// As one gas ([`GasModel::collision_rate`] and the rest) a mixture is its
/// first gas alone.
#[derive(Debug, Clone, PartialEq)]
pub struct Mixture<G> {
    masses: Vec<f64>,
    /// `pairs[first * gases + second]`, the same both ways round.
    pairs: Vec<G>,
}

impl<G: GasModel + Clone> Mixture<G> {
    /// Two gases of the masses `masses`: `alike[i]` is the model of two
    /// particles of gas `i`, and `unlike` that of one of each.
    ///
    /// # Panics
    ///
    /// If a mass is not a positive number.
    pub fn of_two(masses: [f64; 2], alike: [G; 2], unlike: G) -> Self {
        assert!(
            masses.iter().all(|&mass| mass > 0.0 && mass.is_finite()),
            "a mass must be positive"
        );
        let [first, second] = alike;
        Self {
            masses: masses.to_vec(),
            pairs: vec![first, unlike.clone(), unlike, second],
        }
    }
}

impl<G> Mixture<G> {
    /// The mass of a molecule of each gas.
    pub fn masses(&self) -> &[f64] {
        &self.masses
    }

    /// The model of a pair of the gases `first` and `second`.
    pub fn pair(&self, first: usize, second: usize) -> &G {
        &self.pairs[first * self.masses.len() + second]
    }
}

impl<G: GasModel> GasModel for Mixture<G> {
    fn collision_rate(&self, relative_speed: f64) -> f64 {
        self.pairs[0].collision_rate(relative_speed)
    }

    fn bound(&self, velocities: &[Vector]) -> f64 {
        self.pairs[0].bound(velocities)
    }

    fn scatter(&self, relative_velocity: Vector, relative_speed: f64, rng: &mut Rng) -> Vector {
        self.pairs[0].scatter(relative_velocity, relative_speed, rng)
    }

    fn gases(&self) -> usize {
        self.masses.len()
    }

    fn rate_between(&self, first: usize, second: usize, relative_speed: f64) -> f64 {
        self.pair(first, second).collision_rate(relative_speed)
    }

    fn bounds_between(&self, velocities: &[Vector], gases_of: &[u8], bounds: &mut Vec<f64>) {
        let gases = self.masses.len();
        relative_speed_bounds(velocities, gases_of, gases, bounds);
        for first in 0..gases {
            for second in 0..gases {
                let at = first * gases + second;
                bounds[at] = self.pairs[at].collision_rate(bounds[at]);
            }
        }
    }

    fn share_between(&self, first: usize, second: usize) -> f64 {
        self.masses[second] / (self.masses[first] + self.masses[second])
    }

    fn scatter_between(
        &self,
        first: usize,
        second: usize,
        relative_velocity: Vector,
        relative_speed: f64,
        rng: &mut Rng,
    ) -> Vector {
        self.pair(first, second)
            .scatter(relative_velocity, relative_speed, rng)
    }
}

/// Maxwell molecules: the collision rate does not depend on the relative
/// speed. The bound is exact and no pair is turned down.
#[derive(Debug, Clone, PartialEq)]
pub struct MaxwellMolecules {
    rate: f64,
}

impl MaxwellMolecules {
    /// Maxwell molecules of the collision rate `σ_T c_r = rate`.
    ///
    /// # Panics
    ///
    /// If `rate` is not a positive number.
    pub fn new(rate: f64) -> Self {
        assert!(
            rate > 0.0 && rate.is_finite(),
            "the collision rate must be positive"
        );
        Self { rate }
    }
}

impl GasModel for MaxwellMolecules {
    fn collision_rate(&self, _relative_speed: f64) -> f64 {
        self.rate
    }

    fn bound(&self, _velocities: &[Vector]) -> f64 {
        self.rate
    }
}

/// Hard spheres: a constant cross section, and a collision rate
/// proportional to the relative speed.
#[derive(Debug, Clone, PartialEq)]
pub struct HardSpheres {
    cross_section: f64,
}

impl HardSpheres {
    /// Hard spheres of the total cross section `σ_T`.
    ///
    /// # Panics
    ///
    /// If `cross_section` is not a positive number.
    pub fn new(cross_section: f64) -> Self {
        assert!(
            cross_section > 0.0 && cross_section.is_finite(),
            "the cross section must be positive"
        );
        Self { cross_section }
    }

    /// Hard spheres of the given diameter: `σ_T = π d²`, Eq. (2).
    pub fn with_diameter(diameter: f64) -> Self {
        Self::new(std::f64::consts::PI * diameter * diameter)
    }
}

impl GasModel for HardSpheres {
    fn collision_rate(&self, relative_speed: f64) -> f64 {
        self.cross_section * relative_speed
    }

    fn bound(&self, velocities: &[Vector]) -> f64 {
        self.cross_section * relative_speed_bound(velocities)
    }
}

/// Variable hard spheres: a cross section that falls with the relative
/// speed, `σ_T = σ_ref (c_ref / c_r)^(2ω-1)`, where `ω` is the exponent of
/// the temperature in the viscosity of the gas.
///
/// At `ω = 1/2` these are hard spheres, and at `ω = 1` Maxwell molecules.
#[derive(Debug, Clone, PartialEq)]
pub struct VariableHardSpheres {
    /// `σ_ref c_ref^(2ω-1)`.
    factor: f64,
    /// `2 - 2ω`, between 0 and 1.
    power: f64,
}

impl VariableHardSpheres {
    /// Variable hard spheres of the cross section `cross_section` at the
    /// relative speed `reference_speed`, and of the viscosity exponent
    /// `omega`.
    ///
    /// # Panics
    ///
    /// If `cross_section` or `reference_speed` is not a positive number, or
    /// if `omega` is outside `[1/2, 1]`. Above 1 the collision rate grows
    /// without limit as the relative speed falls, and has no bound.
    pub fn new(cross_section: f64, reference_speed: f64, omega: f64) -> Self {
        assert!(
            cross_section > 0.0 && cross_section.is_finite(),
            "the cross section must be positive"
        );
        assert!(
            reference_speed > 0.0 && reference_speed.is_finite(),
            "the reference speed must be positive"
        );
        assert!(
            (0.5..=1.0).contains(&omega),
            "the viscosity exponent must be between 1/2 and 1"
        );
        Self {
            factor: cross_section * math::pow(reference_speed, 2.0 * omega - 1.0),
            power: 2.0 - 2.0 * omega,
        }
    }
}

impl GasModel for VariableHardSpheres {
    fn collision_rate(&self, relative_speed: f64) -> f64 {
        self.factor * math::pow(relative_speed, self.power)
    }

    fn bound(&self, velocities: &[Vector]) -> f64 {
        // The rate does not fall as the relative speed grows, so it is
        // largest at the largest relative speed.
        self.collision_rate(relative_speed_bound(velocities))
    }
}

/// An upper bound of the relative speed of any two of the given velocities,
/// found in two passes over them.
///
/// Two bounds hold for any set of points, and the smaller is taken: the
/// diagonal of the box that holds them, and twice the largest distance from
/// the centre of that box.
pub fn relative_speed_bound(velocities: &[Vector]) -> f64 {
    let Some(&first) = velocities.first() else {
        return 0.0;
    };

    let (mut low, mut high) = (first, first);
    for velocity in velocities {
        for axis in 0..3 {
            low[axis] = low[axis].min(velocity[axis]);
            high[axis] = high[axis].max(velocity[axis]);
        }
    }
    let diagonal = norm(sub(high, low));

    let centre = [
        0.5 * (low[0] + high[0]),
        0.5 * (low[1] + high[1]),
        0.5 * (low[2] + high[2]),
    ];
    let mut farthest_squared: f64 = 0.0;
    for &velocity in velocities {
        let from_centre = sub(velocity, centre);
        let squared = from_centre[0] * from_centre[0]
            + from_centre[1] * from_centre[1]
            + from_centre[2] * from_centre[2];
        farthest_squared = farthest_squared.max(squared);
    }

    diagonal.min(2.0 * farthest_squared.sqrt())
}

/// An upper bound of the relative speed of a particle of one gas and a
/// particle of another, for each pair of gases, in two passes over the
/// particles: `bounds[first * gases + second]`.
///
/// For two gases the smaller of two bounds is taken: the diagonal of the
/// box that holds the particles of both, and the distance between the
/// centres of their two boxes with the largest distance of a particle of
/// each from the centre of its own. For two particles of one gas that is
/// [`relative_speed_bound`]. A gas that the cell has no particle of has a
/// bound of nothing with every gas.
pub fn relative_speed_bounds(
    velocities: &[Vector],
    gases_of: &[u8],
    gases: usize,
    bounds: &mut Vec<f64>,
) {
    let nowhere = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    let mut boxes = vec![nowhere; gases];
    for (velocity, &gas) in velocities.iter().zip(gases_of) {
        let (low, high) = &mut boxes[gas as usize];
        for axis in 0..3 {
            low[axis] = low[axis].min(velocity[axis]);
            high[axis] = high[axis].max(velocity[axis]);
        }
    }
    let centres: Vec<Vector> = boxes
        .iter()
        .map(|(low, high)| {
            [
                0.5 * (low[0] + high[0]),
                0.5 * (low[1] + high[1]),
                0.5 * (low[2] + high[2]),
            ]
        })
        .collect();
    let mut farthest_squared = vec![0.0_f64; gases];
    for (&velocity, &gas) in velocities.iter().zip(gases_of) {
        let from_centre = sub(velocity, centres[gas as usize]);
        let squared = from_centre[0] * from_centre[0]
            + from_centre[1] * from_centre[1]
            + from_centre[2] * from_centre[2];
        farthest_squared[gas as usize] = farthest_squared[gas as usize].max(squared);
    }
    bounds.clear();
    bounds.resize(gases * gases, 0.0);
    for first in 0..gases {
        for second in first..gases {
            let ((low_a, high_a), (low_b, high_b)) = (boxes[first], boxes[second]);
            if low_a[0] > high_a[0] || low_b[0] > high_b[0] {
                // The cell has no particle of one of the two.
                continue;
            }
            let mut diagonal = [0.0; 3];
            for axis in 0..3 {
                diagonal[axis] = high_a[axis].max(high_b[axis]) - low_a[axis].min(low_b[axis]);
            }
            let between = norm(sub(centres[first], centres[second]))
                + farthest_squared[first].sqrt()
                + farthest_squared[second].sqrt();
            let bound = norm(diagonal).min(between);
            bounds[first * gases + second] = bound;
            bounds[second * gases + first] = bound;
        }
    }
}
