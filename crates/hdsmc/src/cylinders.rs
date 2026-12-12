//! A gas between two cylinders with one axis: two dimensions in space,
//! the radius and the height, and three in velocity.
//!
//! The gas is the same at every angle about the axis. A particle has a
//! radius `r`, a height `z` along the axis, and a velocity with its three
//! components along the radius, around the axis and along it,
//! `[v_r, v_θ, v_z]`, at the place where the particle is. The space between
//! the cylinders is cut into shells along the radius and into layers along
//! the axis, and a cell is a ring: one shell of one layer. The particles
//! of a cell collide with each other, by whatever scheme fills the slot of
//! the collision step ([`crate::step::CollisionStep`]).
//!
//! With one layer and periodic ends the gas is the same at every height
//! too, and the domain has one dimension in space, the radius.
//!
//! There need be no inner cylinder: with an inner radius of nothing the
//! gas fills the outer cylinder to its axis.
//!
//! # Free flight
//!
//! A particle flies in a straight line, and a straight line is not one in
//! `r`: seen from the axis the particle comes nearer and goes away again.
//! In the plane across the axis, a particle at the radius `r` is put at
//! `(r, 0)` with the velocity `(v_r, v_θ)`, flies to `(r + v_r t, v_θ t)`,
//! and its velocity is written again along the radius and around the axis
//! of the place that it has come to. Nothing is left out by this, and the
//! angular momentum of the particle, `r v_θ`, is kept to rounding.
//!
//! # Units
//!
//! The mass of a molecule is one, and a temperature is `kT/m`. A cell is
//! the whole ring about the axis, so its volume is `π (r₂² - r₁²)` times
//! the height of its layer.

use std::f64::consts::PI;

use crate::domain::{Collisions, Sorted};
use crate::gas::GasModel;
use crate::math;
use crate::random::Rng;
use crate::step::CollisionStep;
use crate::tally::Tally;
use crate::vector::{Vector, dot};

pub use crate::domain::{Density, Profile, Refused, Splitting};

/// A wall that is a cylinder about the axis.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Cylinder {
    /// Takes up every particle that hits it and sends it back as gas at
    /// its own temperature, moving with it: full accommodation.
    Diffuse {
        /// The temperature of the wall, `kT/m`.
        temperature: f64,
        /// The speed of the surface of the wall around the axis: its rate
        /// of turning times its radius.
        speed: f64,
    },
    /// Sends every particle back as a mirror does: the component of the
    /// velocity along the radius changes its sign.
    Specular,
}

impl Cylinder {
    /// A diffuse wall at rest at the given temperature.
    pub fn at_rest(temperature: f64) -> Self {
        Self::Diffuse {
            temperature,
            speed: 0.0,
        }
    }

    /// A diffuse wall at the given temperature whose surface moves around
    /// the axis at `speed`.
    pub fn turning(temperature: f64, speed: f64) -> Self {
        Self::Diffuse { temperature, speed }
    }
}

/// The two ends of the domain along the axis, at `z = 0` and at
/// `z = height`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Ends {
    /// No ends: a particle that leaves at one comes in at the other.
    Periodic,
    /// Two mirrors: the component of the velocity along the axis changes
    /// its sign.
    Mirrors,
}

/// How the space between the cylinders is cut into shells.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Shells {
    /// Every shell is as thick as the others. A shell farther out is
    /// larger, and holds more particles.
    EqualWidth,
    /// Every shell has the volume of the others. A shell farther out is
    /// thinner.
    EqualVolume,
}

/// One of the two cylinders.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Side {
    Inner,
    Outer,
}

/// The shape of the domain and its cells.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Shape {
    /// The radius of the inner cylinder, or nothing where there is none.
    pub inner_radius: f64,
    /// The radius of the outer cylinder.
    pub outer_radius: f64,
    /// The height of the domain along the axis.
    pub height: f64,
    /// The number of shells along the radius.
    pub shells: usize,
    /// The number of layers along the axis.
    pub layers: usize,
    /// How the shells are cut.
    pub spacing: Shells,
}

/// The walls of the domain.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Walls {
    /// The inner cylinder. It is not looked at where the inner radius is
    /// nothing.
    pub inner: Cylinder,
    /// The outer cylinder.
    pub outer: Cylinder,
    /// The two ends along the axis.
    pub ends: Ends,
}

/// What a cylinder was given by the particles that hit it, since the count
/// was last cleared: summed over the model particles, each with mass one.
/// Times the molecules that a particle stands for, and over the time, it
/// is the force, the torque and the heat on the wall.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Exchange {
    /// The particles that hit the wall.
    pub hits: u64,
    /// The momentum along the radius that the wall was given: what the
    /// particles came with less what they left with.
    pub radial_momentum: f64,
    /// The angular momentum about the axis that the wall was given: the
    /// torque on it.
    pub angular_momentum: f64,
    /// The momentum along the axis that the wall was given.
    pub axial_momentum: f64,
    /// The energy that the wall was given.
    pub energy: f64,
}

impl Exchange {
    fn add(&mut self, radius: f64, mass: f64, came: Vector, left: Vector) {
        self.hits += 1;
        self.radial_momentum += mass * (came[0] - left[0]);
        self.angular_momentum += mass * radius * (came[1] - left[1]);
        self.axial_momentum += mass * (came[2] - left[2]);
        self.energy += 0.5 * mass * (dot(came, came) - dot(left, left));
    }

    fn and(mut self, other: &Exchange) -> Exchange {
        self.hits += other.hits;
        self.radial_momentum += other.radial_momentum;
        self.angular_momentum += other.angular_momentum;
        self.axial_momentum += other.axial_momentum;
        self.energy += other.energy;
        self
    }
}

/// What the particles carried across the surface between two shells, over
/// the whole height of the domain, since the count was last cleared: what
/// went outwards, less what came back. Summed over the model particles,
/// each with mass one.
///
/// A particle in free flight keeps its angular momentum about the axis,
/// its momentum along the axis and its energy, so in a steady flow each
/// of these is the same at every such surface and at the two cylinders:
/// the torque that the gas passes from one cylinder to the other, and the
/// heat.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Crossed {
    /// The particles.
    pub particles: f64,
    /// Their angular momentum about the axis, `r v_θ`.
    pub angular_momentum: f64,
    /// Their momentum along the axis.
    pub axial_momentum: f64,
    /// Their energy.
    pub energy: f64,
}

/// Counts a flight from the shell `from` to the shell `to` at the surfaces
/// between them. A flight that comes nearer the axis and goes away again
/// crosses a surface twice and carries nothing across it, so only the
/// shells that it began and ended in are looked at.
fn cross(
    crossed: &mut [Crossed],
    from: usize,
    to: usize,
    radius: f64,
    mass: f64,
    velocity: Vector,
) {
    let (faces, towards) = if to > from {
        (from + 1..to + 1, 1.0)
    } else {
        (to + 1..from + 1, -1.0)
    };
    let angular_momentum = mass * radius * velocity[1];
    let energy = 0.5 * mass * dot(velocity, velocity);
    for face in faces {
        let crossed = &mut crossed[face];
        crossed.particles += towards;
        crossed.angular_momentum += towards * angular_momentum;
        crossed.axial_momentum += towards * mass * velocity[2];
        crossed.energy += towards * energy;
    }
}

/// The shells and the layers: where a place is among the cells.
#[derive(Debug, Clone)]
struct Grid {
    shape: Shape,
    /// The radii of the surfaces between the shells, with the two
    /// cylinders: one more than there are shells.
    edges: Vec<f64>,
    /// `outer² - inner²`.
    squares: f64,
}

impl Grid {
    fn shell_of(&self, radius: f64) -> usize {
        let Shape {
            inner_radius,
            outer_radius,
            shells,
            spacing,
            ..
        } = self.shape;
        let share = match spacing {
            Shells::EqualWidth => (radius - inner_radius) / (outer_radius - inner_radius),
            Shells::EqualVolume => (radius * radius - inner_radius * inner_radius) / self.squares,
        };
        // A particle on the outer cylinder is in the last shell.
        ((share * shells as f64) as usize).min(shells - 1)
    }

    fn layer_of(&self, height: f64) -> usize {
        let layers = self.shape.layers;
        ((height / self.shape.height * layers as f64) as usize).min(layers - 1)
    }

    fn cell_of(&self, radius: f64, height: f64) -> usize {
        self.layer_of(height) * self.shape.shells + self.shell_of(radius)
    }

    /// The volume of a cell: a ring.
    fn volume_of(&self, cell: usize) -> f64 {
        let shell = cell % self.shape.shells;
        let (inner, outer) = (self.edges[shell], self.edges[shell + 1]);
        PI * (outer * outer - inner * inner) * self.shape.height / self.shape.layers as f64
    }
}

/// A gas between two cylinders, with the memory `M` that the scheme of its
/// collision step keeps for each cell.
#[derive(Debug, Clone)]
pub struct Cylinders<M> {
    grid: Grid,
    walls: Walls,
    molecules_per_particle: f64,

    radii: Vec<f64>,
    heights: Vec<f64>,
    velocities: Vec<Vector>,
    /// The gas of each particle, in a mixture. Empty for one gas.
    gases: Vec<u8>,
    /// The mass of a molecule of each gas of a mixture. Empty for one
    /// gas, whose molecules have the mass one.
    masses: Vec<f64>,
    /// Where the particles of each cell begin, and after the last cell
    /// where they end. True of the particles as they were last sorted.
    starts: Vec<usize>,

    collisions: Collisions<M>,
    /// What each cylinder was given, in each layer: those of the inner
    /// cylinder, and then those of the outer.
    exchange: Vec<Exchange>,
    /// What crossed each surface between two shells: the surface `k` is at
    /// the radius `edges[k]`. The first and the last are the cylinders, and
    /// nothing crosses them.
    crossed: Vec<Crossed>,
    time: f64,

    // Room that the sorting uses.
    cell_of: Vec<u32>,
    next: Vec<usize>,
    radii_sorted: Vec<f64>,
    heights_sorted: Vec<f64>,
    velocities_sorted: Vec<Vector>,
    gases_sorted: Vec<u8>,
}

impl<M: Default + Clone> Cylinders<M> {
    /// An empty domain of the given shape, in which every model particle
    /// stands for `molecules_per_particle` molecules.
    ///
    /// # Panics
    ///
    /// If the outer radius is not above the inner one, if the inner radius
    /// is below nothing, if the height or `molecules_per_particle` is not
    /// a positive number, if there is no shell or no layer, or if a wall
    /// has a temperature that is not positive.
    pub fn new(shape: Shape, walls: Walls, molecules_per_particle: f64) -> Self {
        let Shape {
            inner_radius,
            outer_radius,
            height,
            shells,
            layers,
            spacing,
        } = shape;
        assert!(
            inner_radius >= 0.0 && outer_radius > inner_radius && outer_radius.is_finite(),
            "the outer cylinder must be outside the inner one"
        );
        assert!(
            height > 0.0 && height.is_finite(),
            "the height must be positive"
        );
        assert!(
            shells > 0 && layers > 0 && shells.saturating_mul(layers) <= u32::MAX as usize,
            "there must be a cell"
        );
        assert!(
            molecules_per_particle > 0.0 && molecules_per_particle.is_finite(),
            "the molecules that a particle stands for must be positive"
        );
        for wall in [walls.inner, walls.outer] {
            if let Cylinder::Diffuse { temperature, speed } = wall {
                assert!(
                    temperature > 0.0 && temperature.is_finite() && speed.is_finite(),
                    "the temperature of a wall must be positive"
                );
            }
        }
        let squares = outer_radius * outer_radius - inner_radius * inner_radius;
        let mut edges: Vec<f64> = (0..=shells)
            .map(|edge| {
                let share = edge as f64 / shells as f64;
                match spacing {
                    Shells::EqualWidth => inner_radius + share * (outer_radius - inner_radius),
                    Shells::EqualVolume => (inner_radius * inner_radius + share * squares).sqrt(),
                }
            })
            .collect();
        edges[shells] = outer_radius;
        let cells = shells * layers;
        Self {
            grid: Grid {
                shape,
                edges,
                squares,
            },
            walls,
            molecules_per_particle,
            radii: Vec::new(),
            heights: Vec::new(),
            velocities: Vec::new(),
            gases: Vec::new(),
            masses: Vec::new(),
            starts: vec![0; cells + 1],
            collisions: Collisions::new(cells),
            exchange: vec![Exchange::default(); 2 * layers],
            crossed: vec![Crossed::default(); shells + 1],
            time: 0.0,
            cell_of: Vec::new(),
            next: vec![0; cells],
            radii_sorted: Vec::new(),
            heights_sorted: Vec::new(),
            velocities_sorted: Vec::new(),
            gases_sorted: Vec::new(),
        }
    }

    /// The same domain, with the collision step of a cell given the number
    /// density that `density` says.
    ///
    /// # Panics
    ///
    /// If the mean of [`Density::Averaged`] looks back over less than one
    /// step.
    pub fn with_density(mut self, density: Density) -> Self {
        self.collisions.set_density(density);
        self
    }

    /// Adds a particle at the given radius and height, with the velocity
    /// `[v_r, v_θ, v_z]`.
    ///
    /// # Panics
    ///
    /// If the place is not between the cylinders and the ends.
    pub fn add(&mut self, radius: f64, height: f64, velocity: Vector) {
        let shape = &self.grid.shape;
        assert!(
            (shape.inner_radius..=shape.outer_radius).contains(&radius)
                && (0.0..=shape.height).contains(&height),
            "a particle must be between the cylinders and the ends"
        );
        self.radii.push(radius);
        self.heights.push(height);
        self.velocities.push(velocity);
        if !self.masses.is_empty() {
            self.gases.push(0);
        }
    }

    /// Adds a particle of the gas `gas` of a mixture, counted from 0.
    ///
    /// # Panics
    ///
    /// If the domain is not of a mixture ([`Cylinders::of_gases`]) or has
    /// no such gas, or if the particle is not between the cylinders and
    /// the ends.
    pub fn add_of_gas(&mut self, gas: usize, radius: f64, height: f64, velocity: Vector) {
        assert!(gas < self.masses.len(), "the mixture has no such gas");
        self.add(radius, height, velocity);
        *self.gases.last_mut().expect("a particle was added") = gas as u8;
    }

    /// The domain for a mixture of gases whose molecules have the masses
    /// `masses`: every particle is of one of them, and the collision step
    /// of a cell is given the gas of each
    /// ([`crate::step::Cell::of_gases`]). A wall at the temperature `T`
    /// sends a molecule of the mass `m` back with the thermal speed
    /// `√(T/m)`: the temperature of a wall is `kT` then, and what the
    /// walls are given and what crosses a surface is counted with the
    /// masses.
    ///
    /// # Panics
    ///
    /// If there are particles already, no gas or more than 255, or a mass
    /// that is not positive.
    pub fn of_gases(mut self, masses: &[f64]) -> Self {
        assert!(
            self.radii.is_empty(),
            "the gases are given before the particles"
        );
        assert!(
            !masses.is_empty() && masses.len() <= u8::MAX as usize,
            "a mixture has between 1 and 255 gases"
        );
        assert!(
            masses.iter().all(|&mass| mass > 0.0 && mass.is_finite()),
            "the mass of a molecule must be positive"
        );
        self.masses = masses.to_vec();
        self
    }

    /// Adds `particles` particles, each at a place drawn evenly over the
    /// volume between the cylinders, with a velocity from the gas that
    /// `gas_at` gives for that radius and height: its mean velocity
    /// `[u_r, u_θ, u_z]` and its temperature.
    pub fn fill(
        &mut self,
        particles: usize,
        mut gas_at: impl FnMut(f64, f64) -> (Vector, f64),
        rng: &mut Rng,
    ) {
        let shape = self.grid.shape;
        self.radii.reserve(particles);
        self.heights.reserve(particles);
        self.velocities.reserve(particles);
        for _ in 0..particles {
            // Evenly over the volume: the square of the radius is even.
            let radius = (shape.inner_radius * shape.inner_radius
                + self.grid.squares * rng.uniform())
            .sqrt()
            .clamp(shape.inner_radius, shape.outer_radius);
            let height = shape.height * rng.uniform();
            let (mean, temperature) = gas_at(radius, height);
            let width = temperature.sqrt();
            let velocity = [
                mean[0] + width * rng.normal(),
                mean[1] + width * rng.normal(),
                mean[2] + width * rng.normal(),
            ];
            self.add(radius, height, velocity);
        }
    }

    /// The shape of the domain and its cells.
    pub fn shape(&self) -> &Shape {
        &self.grid.shape
    }

    /// The volume between the cylinders and the ends.
    pub fn volume(&self) -> f64 {
        PI * self.grid.squares * self.grid.shape.height
    }

    /// The number of cells: the shells times the layers.
    pub fn cells(&self) -> usize {
        self.starts.len() - 1
    }

    /// The molecules that a model particle stands for.
    pub fn molecules_per_particle(&self) -> f64 {
        self.molecules_per_particle
    }

    /// The time since the domain was made.
    pub fn time(&self) -> f64 {
        self.time
    }

    /// The radii of the particles.
    pub fn radii(&self) -> &[f64] {
        &self.radii
    }

    /// The heights of the particles along the axis, in the order of their
    /// radii.
    pub fn heights(&self) -> &[f64] {
        &self.heights
    }

    /// The velocities of the particles, `[v_r, v_θ, v_z]`, in the order of
    /// their radii.
    pub fn velocities(&self) -> &[Vector] {
        &self.velocities
    }

    /// The velocities of the particles, to be changed.
    pub fn velocities_mut(&mut self) -> &mut [Vector] {
        &mut self.velocities
    }

    /// The gas of each particle of a mixture, in the order of
    /// [`Cylinders::radii`]. Empty for one gas.
    pub fn gases(&self) -> &[u8] {
        &self.gases
    }

    /// The mass of a molecule of each gas of a mixture. Empty for one gas.
    pub fn masses(&self) -> &[f64] {
        &self.masses
    }

    /// The shell that a radius is in, counted from the inner cylinder.
    pub fn shell_of(&self, radius: f64) -> usize {
        self.grid.shell_of(radius)
    }

    /// The layer that a height is in, counted from `z = 0`.
    pub fn layer_of(&self, height: f64) -> usize {
        self.grid.layer_of(height)
    }

    /// The cell that a place is in: the cells of a layer are in the order
    /// of their shells, and the layers follow one another.
    pub fn cell_of(&self, radius: f64, height: f64) -> usize {
        self.grid.cell_of(radius, height)
    }

    /// The cell that is the given shell of the given layer.
    pub fn cell(&self, shell: usize, layer: usize) -> usize {
        layer * self.grid.shape.shells + shell
    }

    /// The radii of the surfaces between the shells, with the two
    /// cylinders: the shell `k` is between `edges[k]` and `edges[k + 1]`.
    pub fn edges(&self) -> &[f64] {
        &self.grid.edges
    }

    /// The radius of the middle of a shell.
    pub fn radius_of(&self, shell: usize) -> f64 {
        0.5 * (self.grid.edges[shell] + self.grid.edges[shell + 1])
    }

    /// The height of the middle of a layer.
    pub fn height_of(&self, layer: usize) -> f64 {
        (layer as f64 + 0.5) * self.grid.shape.height / self.grid.shape.layers as f64
    }

    /// The volume of a cell.
    pub fn volume_of(&self, cell: usize) -> f64 {
        self.grid.volume_of(cell)
    }

    /// What a cylinder was given over its whole height since the counts
    /// were last cleared.
    pub fn exchange(&self, side: Side) -> Exchange {
        let layers = self.grid.shape.layers;
        let from = side as usize * layers;
        self.exchange[from..from + layers]
            .iter()
            .fold(Exchange::default(), Exchange::and)
    }

    /// What a cylinder was given in one layer since the counts were last
    /// cleared.
    ///
    /// # Panics
    ///
    /// If there is no such layer.
    pub fn exchange_in(&self, side: Side, layer: usize) -> &Exchange {
        let layers = self.grid.shape.layers;
        assert!(layer < layers, "there is no such layer");
        &self.exchange[side as usize * layers + layer]
    }

    /// What crossed the surface at the radius `edges[face]`, over the
    /// whole height, since the counts were last cleared. The first and
    /// the last are the cylinders, and nothing crosses them: see
    /// [`Cylinders::exchange`].
    ///
    /// # Panics
    ///
    /// If there is no such surface.
    pub fn crossed(&self, face: usize) -> &Crossed {
        assert!(face < self.crossed.len(), "there is no such surface");
        &self.crossed[face]
    }

    /// What the collision steps of the domain reported, added up since the
    /// counts were last cleared.
    pub fn tally(&self) -> &Tally {
        &self.collisions.tally
    }

    /// Clears the counts: what the cylinders were given, what crossed the
    /// surfaces between the shells, and what the collision steps reported.
    pub fn clear_counts(&mut self) {
        self.exchange.fill(Exchange::default());
        self.crossed.fill(Crossed::default());
        self.collisions.tally = Tally::new();
    }

    /// A profile with nothing in it, for [`Cylinders::sample`]. The first
    /// axis of its moments is the radius, the second is around the axis
    /// and the third along it.
    pub fn profile(&self) -> Profile {
        Profile::new(
            (0..self.cells())
                .map(|cell| self.molecules_per_particle / self.grid.volume_of(cell))
                .collect(),
        )
    }

    /// Adds the particles as they are now to a profile.
    ///
    /// # Panics
    ///
    /// If the profile is not of this domain.
    pub fn sample(&self, profile: &mut Profile) {
        assert_eq!(
            profile.cells(),
            self.cells(),
            "the profile is of another domain"
        );
        profile.count_a_sample();
        for ((&radius, &height), &velocity) in
            self.radii.iter().zip(&self.heights).zip(&self.velocities)
        {
            profile.add_particle(self.grid.cell_of(radius, height), velocity);
        }
    }

    /// Adds the particles of one gas of a mixture as they are now to a
    /// profile.
    ///
    /// # Panics
    ///
    /// If the profile is not of this domain, or the mixture has no such
    /// gas.
    pub fn sample_gas(&self, gas: usize, profile: &mut Profile) {
        assert_eq!(
            profile.cells(),
            self.cells(),
            "the profile is of another domain"
        );
        assert!(gas < self.masses.len(), "the mixture has no such gas");
        profile.count_a_sample();
        for (((&radius, &height), &velocity), &of) in self
            .radii
            .iter()
            .zip(&self.heights)
            .zip(&self.velocities)
            .zip(&self.gases)
        {
            if of as usize == gas {
                profile.add_particle(self.grid.cell_of(radius, height), velocity);
            }
        }
    }

    /// One time step: free flight and collisions, in the turns that
    /// `splitting` says.
    pub fn advance<S, G>(
        &mut self,
        scheme: &mut S,
        gas: &G,
        time_step: f64,
        splitting: Splitting,
        rng: &mut Rng,
    ) -> Result<(), Refused>
    where
        S: CollisionStep<Memory = M>,
        G: GasModel + ?Sized,
    {
        match splitting {
            Splitting::InTurn => {
                self.drift(time_step, rng);
                self.collide(scheme, gas, time_step, rng)?;
            }
            Splitting::Strang => {
                self.drift(0.5 * time_step, rng);
                self.collide(scheme, gas, time_step, rng)?;
                self.drift(0.5 * time_step, rng);
            }
        }
        Ok(())
    }

    /// Free flight for the time `time`: every particle moves in a straight
    /// line, and one that reaches a cylinder or an end is dealt with there
    /// and moves on for what is left of the time.
    pub fn drift(&mut self, time: f64, rng: &mut Rng) {
        let grid = &self.grid;
        let Shape {
            inner_radius,
            outer_radius,
            height: top,
            layers,
            shells,
            ..
        } = grid.shape;
        let walls = self.walls;
        let crossed = &mut self.crossed;
        let exchange = &mut self.exchange;
        // The mass of each particle: one, but in a mixture.
        let (gases, masses) = (&self.gases, &self.masses);
        for (particle, ((radius, height), velocity)) in self
            .radii
            .iter_mut()
            .zip(&mut self.heights)
            .zip(&mut self.velocities)
            .enumerate()
        {
            let mass = gases.get(particle).map_or(1.0, |&gas| masses[gas as usize]);
            let mut left = time;
            loop {
                let [along, around, _] = *velocity;
                // The square of the speed in the plane across the axis.
                let planar = along * along + around * around;
                // The time to the cylinder that the straight line meets
                // first: the inner one if the line reaches it, and the
                // outer one if not.
                let mut hit = None;
                if planar > 0.0 {
                    if inner_radius > 0.0 && along < 0.0 {
                        let under = *radius * *radius * along * along
                            - planar * (*radius * *radius - inner_radius * inner_radius);
                        if under >= 0.0 {
                            let after = (-*radius * along - under.sqrt()) / planar;
                            hit = Some((after.max(0.0), Side::Inner));
                        }
                    }
                    if hit.is_none() {
                        let under = *radius * *radius * along * along
                            + planar * (outer_radius * outer_radius - *radius * *radius);
                        let after = (-*radius * along + under.max(0.0).sqrt()) / planar;
                        hit = Some((after.max(0.0), Side::Outer));
                    }
                }
                let (flight, at) = match hit {
                    Some((after, side)) if after < left => (after, Some(side)),
                    _ => (left, None),
                };
                // The place that the flight ends at, in the plane across
                // the axis, and along the axis.
                let (x, y) = (*radius + along * flight, around * flight);
                *height = fold(*height + velocity[2] * flight, top, walls.ends, velocity);
                let from = grid.shell_of(*radius);
                let Some(side) = at else {
                    let reached = (x * x + y * y).sqrt();
                    if reached > 0.0 {
                        // The same velocity, along the radius and around
                        // the axis of the new place.
                        velocity[0] = (along * x + around * y) / reached;
                        velocity[1] = *radius * around / reached;
                    }
                    let came_from = *radius;
                    *radius = reached.clamp(inner_radius, outer_radius);
                    let to = grid.shell_of(*radius);
                    if to != from {
                        // What it carries is kept in flight: taken at the
                        // place that the flight began at.
                        cross(
                            crossed,
                            from,
                            to,
                            came_from,
                            mass,
                            [along, around, velocity[2]],
                        );
                    }
                    break;
                };
                let (wall, at_radius, shell, into_the_gas) = match side {
                    Side::Inner => (walls.inner, inner_radius, 0, 1.0),
                    Side::Outer => (walls.outer, outer_radius, shells - 1, -1.0),
                };
                if shell != from {
                    cross(
                        crossed,
                        from,
                        shell,
                        *radius,
                        mass,
                        [along, around, velocity[2]],
                    );
                }
                let came = [
                    (along * x + around * y) / at_radius,
                    *radius * around / at_radius,
                    velocity[2],
                ];
                *radius = at_radius;
                if wall == Cylinder::Specular && came[0] == 0.0 {
                    // It touches the mirror with no speed towards it, and
                    // slides along it.
                    *velocity = came;
                    break;
                }
                *velocity = send_back(&wall, into_the_gas, mass, came, rng);
                let layer = grid.layer_of(*height);
                exchange[side as usize * layers + layer].add(at_radius, mass, came, *velocity);
                left -= flight;
            }
        }
        self.time += time;
    }

    /// The collisions of the time `time_step`, in every cell. The time of
    /// the domain is not moved on: free flight does that.
    pub fn collide<S, G>(
        &mut self,
        scheme: &mut S,
        gas: &G,
        time_step: f64,
        rng: &mut Rng,
    ) -> Result<(), Refused>
    where
        S: CollisionStep<Memory = M>,
        G: GasModel + ?Sized,
    {
        self.sort();
        let (grid, molecules) = (&self.grid, self.molecules_per_particle);
        self.collisions.collide(
            Sorted {
                velocities: &mut self.velocities,
                gases: &self.gases,
                starts: &self.starts,
            },
            |cell| molecules / grid.volume_of(cell),
            scheme,
            gas,
            time_step,
            rng,
        )
    }

    /// Puts the particles in the order of their cells, those of a cell in
    /// the order that they had.
    fn sort(&mut self) {
        let particles = self.radii.len();
        let cells = self.cells();
        self.cell_of.clear();
        self.starts.iter_mut().for_each(|start| *start = 0);
        for (&radius, &height) in self.radii.iter().zip(&self.heights) {
            let cell = self.grid.cell_of(radius, height);
            self.cell_of.push(cell as u32);
            self.starts[cell + 1] += 1;
        }
        for cell in 0..cells {
            self.starts[cell + 1] += self.starts[cell];
        }
        self.next.copy_from_slice(&self.starts[..cells]);
        self.radii_sorted.resize(particles, 0.0);
        self.heights_sorted.resize(particles, 0.0);
        self.velocities_sorted.resize(particles, [0.0; 3]);
        self.gases_sorted.resize(self.gases.len(), 0);
        for (particle, &cell) in self.cell_of.iter().enumerate() {
            let place = self.next[cell as usize];
            self.radii_sorted[place] = self.radii[particle];
            self.heights_sorted[place] = self.heights[particle];
            self.velocities_sorted[place] = self.velocities[particle];
            if let Some(&gas) = self.gases.get(particle) {
                self.gases_sorted[place] = gas;
            }
            self.next[cell as usize] += 1;
        }
        std::mem::swap(&mut self.radii, &mut self.radii_sorted);
        std::mem::swap(&mut self.heights, &mut self.heights_sorted);
        std::mem::swap(&mut self.velocities, &mut self.velocities_sorted);
        std::mem::swap(&mut self.gases, &mut self.gases_sorted);
    }
}

/// Brings a height that a flight has reached back between the ends, and
/// turns the velocity along the axis where a mirror did.
fn fold(height: f64, top: f64, ends: Ends, velocity: &mut Vector) -> f64 {
    if (0.0..=top).contains(&height) {
        return height;
    }
    match ends {
        Ends::Periodic => {
            let wrapped = height - top * (height / top).floor();
            // Rounding may leave it a hair outside.
            if (0.0..top).contains(&wrapped) {
                wrapped
            } else {
                0.0
            }
        }
        Ends::Mirrors => {
            // Two mirrors show the domain again and again, turned over
            // every other time.
            let twice = 2.0 * top;
            let within = height - twice * (height / twice).floor();
            if within > top {
                velocity[2] = -velocity[2];
                (twice - within).clamp(0.0, top)
            } else {
                within.clamp(0.0, top)
            }
        }
    }
}

/// The velocity that a wall sends a particle back with, from the one that
/// it came with. `into_the_gas` is the direction along the radius that
/// leads from the wall into the gas: 1 for the inner cylinder, and -1 for
/// the outer. `mass` is the mass of the molecule: one, but in a mixture.
fn send_back(wall: &Cylinder, into_the_gas: f64, mass: f64, came: Vector, rng: &mut Rng) -> Vector {
    match *wall {
        Cylinder::Specular => [-came[0], came[1], came[2]],
        Cylinder::Diffuse { temperature, speed } => {
            // Of the gas at the wall, the particles that leave it in a
            // given time are the fast ones more often than the slow: the
            // component into the gas has the density v e^{-v²/2T}.
            let width = (temperature / mass).sqrt();
            let into = width * (-2.0 * math::ln(1.0 - rng.uniform())).sqrt();
            [
                into_the_gas * into,
                speed + width * rng.normal(),
                width * rng.normal(),
            ]
        }
    }
}
