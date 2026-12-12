//! A gas between two planes: one dimension in space, three in velocity.
//!
//! The planes are at `x = 0` and `x = length`, and the gas is the same at
//! every point of a plane parallel to them. A particle has a place along x
//! and a velocity with all three components. The space between the planes
//! is cut into cells of equal width, and the particles of a cell collide
//! with each other, by whatever scheme fills the slot of the collision
//! step ([`crate::step::CollisionStep`]).
//!
//! A time step is two things done in turn, [`Splitting`]: the particles
//! move freely and meet the ends of the domain, [`Planes::drift`], and the
//! particles of each cell collide, [`Planes::collide`].
//!
//! # Units
//!
//! The mass of a molecule is one, and a temperature is `kT/m`: the mean
//! square of one component of the velocity of a gas at rest. A plane has
//! unit area, so the volume of a cell is its width.
//!
//! # The number density of a cell
//!
//! A collision step is given the number density of its cell, and the
//! particles of a cell come and go. [`Density`] says which number density
//! is given.

use crate::domain::{Collisions, Sorted};
use crate::gas::GasModel;
use crate::math;
use crate::random::Rng;
use crate::step::CollisionStep;
use crate::tally::Tally;
use crate::vector::{Vector, dot};

pub use crate::domain::{Density, Profile, Refused, Splitting};

/// A beam that a wall sends into the gas: particles of one velocity along
/// the normal of the wall.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Beam {
    /// The share of the particles sent back by the wall that leave as the
    /// beam, and not as gas at the temperature of the wall.
    pub share: f64,
    /// The speed of the beam, into the gas.
    pub speed: f64,
    /// How far the particles of the beam are from one velocity: the width
    /// of their scatter along each of the two directions of the wall. The
    /// component into the gas is `speed` exactly, for every one of them.
    pub spread: f64,
}

/// A wall that takes up every particle that hits it and sends it back as
/// gas at its own temperature, moving with it: a diffuse wall, with full
/// accommodation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DiffuseWall {
    /// The temperature of the wall, `kT/m`.
    pub temperature: f64,
    /// The velocity of the wall along itself: along y and along z.
    pub velocity: [f64; 2],
    /// The beam that the wall sends out, if it sends one.
    pub beam: Option<Beam>,
}

impl DiffuseWall {
    /// A wall at rest at the given temperature.
    pub fn at_rest(temperature: f64) -> Self {
        Self {
            temperature,
            velocity: [0.0, 0.0],
            beam: None,
        }
    }

    /// A wall at the given temperature that slides along y at `speed`.
    pub fn sliding(temperature: f64, speed: f64) -> Self {
        Self {
            temperature,
            velocity: [speed, 0.0],
            beam: None,
        }
    }
}

/// A wall.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Wall {
    /// Sends every particle back as gas at its own temperature.
    Diffuse(DiffuseWall),
    /// Sends every particle back as a mirror does: the component of the
    /// velocity along x changes its sign.
    Specular,
}

/// The two ends of the domain.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Ends {
    /// A wall at `x = 0` and a wall at `x = length`.
    Walls(Wall, Wall),
    /// No walls: a particle that leaves at one end comes in at the other.
    Periodic,
}

/// One of the two walls.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Side {
    /// The wall at `x = 0`.
    Low,
    /// The wall at `x = length`.
    High,
}

/// What a wall was given by the particles that hit it, since the count
/// was last cleared: summed over the model particles, each with mass one.
/// Times the molecules that a particle stands for, and over the time, it
/// is the force and the heat on a unit of area of the wall.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Exchange {
    /// The particles that hit the wall.
    pub hits: u64,
    /// The particles that the wall sent out as its beam.
    pub beams: u64,
    /// The momentum that the wall was given: what the particles came with
    /// less what they left with.
    pub momentum: Vector,
    /// The energy that the wall was given.
    pub energy: f64,
}

/// What the particles carried across a face between two cells, since the
/// count was last cleared: what went towards larger x, less what came
/// back. Summed over the model particles, each with mass one. Times the
/// molecules that a particle stands for, and over the time, it is the flux
/// through a unit of area of the face: of molecules, of momentum, which is
/// the stress with the motion of the gas in it, and of energy.
///
/// It is counted from the flights themselves, so it is the flux of the
/// whole time step, whenever in the step the gas is looked at, and in a
/// steady flow it is the same at every face and at the walls.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Crossed {
    /// The particles.
    pub particles: f64,
    /// Their momentum.
    pub momentum: Vector,
    /// Their energy.
    pub energy: f64,
}

impl Crossed {
    fn add(&mut self, mass: f64, velocity: Vector, towards: f64) {
        self.particles += towards;
        for axis in 0..3 {
            self.momentum[axis] += towards * mass * velocity[axis];
        }
        self.energy += towards * 0.5 * mass * dot(velocity, velocity);
    }
}

/// Counts a flight from the cell `from` to the cell `to` at the faces that
/// it crosses. The cells are counted on from the domain where its ends are
/// periodic: the face `k` and the face `k + cells` are one.
fn cross(crossed: &mut [Crossed], cells: i64, from: i64, to: i64, mass: f64, velocity: Vector) {
    if to > from {
        for face in from + 1..=to {
            crossed[face.rem_euclid(cells) as usize].add(mass, velocity, 1.0);
        }
    } else {
        for face in to + 1..=from {
            crossed[face.rem_euclid(cells) as usize].add(mass, velocity, -1.0);
        }
    }
}

/// A gas between two planes, with the memory `M` that the scheme of its
/// collision step keeps for each cell.
#[derive(Debug, Clone)]
pub struct Planes<M> {
    length: f64,
    width: f64,
    ends: Ends,
    molecules_per_particle: f64,

    positions: Vec<f64>,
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
    exchange: [Exchange; 2],
    /// What crossed each face: the face `k` is at `x = k × width`. With
    /// walls, the first and the last are the walls and nothing crosses
    /// them; with periodic ends the last is the first, and not used.
    crossed: Vec<Crossed>,
    time: f64,

    // Room that the sorting uses.
    cell_of: Vec<u32>,
    next: Vec<usize>,
    positions_sorted: Vec<f64>,
    velocities_sorted: Vec<Vector>,
    gases_sorted: Vec<u8>,
}

impl<M: Default + Clone> Planes<M> {
    /// An empty domain of the given length, cut into `cells` cells, in
    /// which every model particle stands for `molecules_per_particle`
    /// molecules for each unit of area of a plane.
    ///
    /// # Panics
    ///
    /// If `length` or `molecules_per_particle` is not a positive number,
    /// if there is no cell, or if a wall has a temperature that is not
    /// positive or a beam whose share is not between 0 and 1.
    pub fn new(length: f64, cells: usize, ends: Ends, molecules_per_particle: f64) -> Self {
        assert!(
            length > 0.0 && length.is_finite(),
            "the length must be positive"
        );
        assert!(
            cells > 0 && cells <= u32::MAX as usize,
            "there must be a cell"
        );
        assert!(
            molecules_per_particle > 0.0 && molecules_per_particle.is_finite(),
            "the molecules that a particle stands for must be positive"
        );
        if let Ends::Walls(low, high) = &ends {
            for wall in [low, high] {
                if let Wall::Diffuse(wall) = wall {
                    assert!(
                        wall.temperature > 0.0 && wall.temperature.is_finite(),
                        "the temperature of a wall must be positive"
                    );
                    if let Some(beam) = wall.beam {
                        assert!(
                            (0.0..=1.0).contains(&beam.share),
                            "the share of a beam must be between 0 and 1"
                        );
                        assert!(
                            beam.speed > 0.0 && beam.spread >= 0.0,
                            "a beam must go into the gas"
                        );
                    }
                }
            }
        }
        Self {
            length,
            width: length / cells as f64,
            ends,
            molecules_per_particle,
            positions: Vec::new(),
            velocities: Vec::new(),
            gases: Vec::new(),
            masses: Vec::new(),
            starts: vec![0; cells + 1],
            collisions: Collisions::new(cells),
            exchange: [Exchange::default(); 2],
            crossed: vec![Crossed::default(); cells + 1],
            time: 0.0,
            cell_of: Vec::new(),
            next: vec![0; cells],
            positions_sorted: Vec::new(),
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
            self.positions.is_empty(),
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

    /// Adds a particle: of the first gas, in a mixture.
    ///
    /// # Panics
    ///
    /// If `position` is not between the planes.
    pub fn add(&mut self, position: f64, velocity: Vector) {
        assert!(
            (0.0..=self.length).contains(&position),
            "a particle must be between the planes"
        );
        self.positions.push(position);
        self.velocities.push(velocity);
        if !self.masses.is_empty() {
            self.gases.push(0);
        }
    }

    /// Adds a particle of the gas `gas` of a mixture, counted from 0.
    ///
    /// # Panics
    ///
    /// If the domain is not of a mixture ([`Planes::of_gases`]) or has no
    /// such gas, or if `position` is not between the planes.
    pub fn add_of_gas(&mut self, gas: usize, position: f64, velocity: Vector) {
        assert!(gas < self.masses.len(), "the mixture has no such gas");
        self.add(position, velocity);
        *self.gases.last_mut().expect("a particle was added") = gas as u8;
    }

    /// Adds `particles` particles, each at a place drawn evenly between
    /// the planes, with a velocity from the gas that `gas_at` gives for
    /// that place: its mean velocity and its temperature.
    pub fn fill(
        &mut self,
        particles: usize,
        mut gas_at: impl FnMut(f64) -> (Vector, f64),
        rng: &mut Rng,
    ) {
        self.positions.reserve(particles);
        self.velocities.reserve(particles);
        for _ in 0..particles {
            let position = self.length * rng.uniform();
            let (mean, temperature) = gas_at(position);
            let width = temperature.sqrt();
            let velocity = [
                mean[0] + width * rng.normal(),
                mean[1] + width * rng.normal(),
                mean[2] + width * rng.normal(),
            ];
            self.add(position, velocity);
        }
    }

    /// The distance between the planes.
    pub fn length(&self) -> f64 {
        self.length
    }

    /// The number of cells.
    pub fn cells(&self) -> usize {
        self.starts.len() - 1
    }

    /// The width of a cell, which is its volume.
    pub fn width(&self) -> f64 {
        self.width
    }

    /// The molecules that a model particle stands for.
    pub fn molecules_per_particle(&self) -> f64 {
        self.molecules_per_particle
    }

    /// The time since the domain was made.
    pub fn time(&self) -> f64 {
        self.time
    }

    /// The places of the particles along x.
    pub fn positions(&self) -> &[f64] {
        &self.positions
    }

    /// The velocities of the particles, in the order of their places.
    pub fn velocities(&self) -> &[Vector] {
        &self.velocities
    }

    /// The velocities of the particles, to be changed.
    pub fn velocities_mut(&mut self) -> &mut [Vector] {
        &mut self.velocities
    }

    /// The gas of each particle of a mixture, in the order of
    /// [`Planes::positions`]. Empty for one gas.
    pub fn gases(&self) -> &[u8] {
        &self.gases
    }

    /// The mass of a molecule of each gas of a mixture. Empty for one gas.
    pub fn masses(&self) -> &[f64] {
        &self.masses
    }

    /// The cell that the place `position` is in.
    pub fn cell_of(&self, position: f64) -> usize {
        // A particle on the far plane is in the last cell.
        ((position / self.width) as usize).min(self.cells() - 1)
    }

    /// The middle of a cell.
    pub fn middle_of(&self, cell: usize) -> f64 {
        (cell as f64 + 0.5) * self.width
    }

    /// What a wall was given since the counts were last cleared.
    pub fn exchange(&self, side: Side) -> &Exchange {
        &self.exchange[side as usize]
    }

    /// What crossed the face at `x = face × width` since the counts were
    /// last cleared. With walls, the faces `0` and `cells` are the walls,
    /// and nothing crosses them: see [`Planes::exchange`]. With periodic
    /// ends they are one face.
    ///
    /// # Panics
    ///
    /// If there is no such face.
    pub fn crossed(&self, face: usize) -> &Crossed {
        assert!(face <= self.cells(), "there is no such face");
        match self.ends {
            Ends::Periodic => &self.crossed[face % self.cells()],
            Ends::Walls(..) => &self.crossed[face],
        }
    }

    /// What the collision steps of the domain reported, added up since the
    /// counts were last cleared.
    pub fn tally(&self) -> &Tally {
        &self.collisions.tally
    }

    /// Clears the counts: what the walls were given, what crossed the
    /// faces, and what the collision steps reported.
    pub fn clear_counts(&mut self) {
        self.exchange = [Exchange::default(); 2];
        self.crossed.fill(Crossed::default());
        self.collisions.tally = Tally::new();
    }

    /// A profile with nothing in it, for [`Planes::sample`].
    pub fn profile(&self) -> Profile {
        Profile::new(vec![self.molecules_per_particle / self.width; self.cells()])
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
        for (&position, &velocity) in self.positions.iter().zip(&self.velocities) {
            profile.add_particle(self.cell_of(position), velocity);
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
        for ((&position, &velocity), &of) in
            self.positions.iter().zip(&self.velocities).zip(&self.gases)
        {
            if of as usize == gas {
                profile.add_particle(self.cell_of(position), velocity);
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
    /// line, and one that reaches an end of the domain is dealt with there
    /// and moves on for what is left of the time.
    pub fn drift(&mut self, time: f64, rng: &mut Rng) {
        let length = self.length;
        let width = self.width;
        let cells = self.cells() as i64;
        // The cell of a place between the planes, as `cell_of` has it.
        let cell = |position: f64| ((position / width) as i64).min(cells - 1);
        let crossed = &mut self.crossed;
        // The mass of each particle: one, but in a mixture.
        let (gases, masses) = (&self.gases, &self.masses);
        let mass_of =
            |particle: usize| gases.get(particle).map_or(1.0, |&gas| masses[gas as usize]);
        match self.ends {
            Ends::Periodic => {
                for (particle, (position, velocity)) in
                    self.positions.iter_mut().zip(&self.velocities).enumerate()
                {
                    let to = *position + velocity[0] * time;
                    // The place is `wrapped`, in the domain counted on
                    // `wraps` times from this one.
                    let mut wraps = (to / length).floor();
                    let mut wrapped = to - length * wraps;
                    // Rounding may leave it a hair outside.
                    if wrapped < 0.0 {
                        wrapped += length;
                        wraps -= 1.0;
                    }
                    if wrapped >= length {
                        wrapped = 0.0;
                        wraps += 1.0;
                    }
                    let from = cell(*position);
                    let reached = cell(wrapped) + wraps as i64 * cells;
                    if reached != from {
                        cross(crossed, cells, from, reached, mass_of(particle), *velocity);
                    }
                    *position = wrapped;
                }
            }
            Ends::Walls(low, high) => {
                let [exchange_low, exchange_high] = &mut self.exchange;
                for (particle, (position, velocity)) in self
                    .positions
                    .iter_mut()
                    .zip(&mut self.velocities)
                    .enumerate()
                {
                    let mass = mass_of(particle);
                    let mut left = time;
                    loop {
                        let from = cell(*position);
                        let to = *position + velocity[0] * left;
                        if to < 0.0 {
                            if from != 0 {
                                cross(crossed, cells, from, 0, mass, *velocity);
                            }
                            left = (left + *position / velocity[0]).max(0.0);
                            *position = 0.0;
                            send_back(&low, 1.0, mass, velocity, exchange_low, rng);
                        } else if to > length {
                            if from != cells - 1 {
                                cross(crossed, cells, from, cells - 1, mass, *velocity);
                            }
                            left = (left - (length - *position) / velocity[0]).max(0.0);
                            *position = length;
                            send_back(&high, -1.0, mass, velocity, exchange_high, rng);
                        } else {
                            let reached = cell(to);
                            if reached != from {
                                cross(crossed, cells, from, reached, mass, *velocity);
                            }
                            *position = to;
                            break;
                        }
                    }
                }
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
        let per_volume = self.molecules_per_particle / self.width;
        self.collisions.collide(
            Sorted {
                velocities: &mut self.velocities,
                gases: &self.gases,
                starts: &self.starts,
            },
            |_| per_volume,
            scheme,
            gas,
            time_step,
            rng,
        )
    }

    /// Puts the particles in the order of their cells, those of a cell in
    /// the order that they had.
    fn sort(&mut self) {
        let particles = self.positions.len();
        let cells = self.cells();
        self.cell_of.clear();
        self.starts.iter_mut().for_each(|start| *start = 0);
        for &position in &self.positions {
            let cell = ((position / self.width) as usize).min(cells - 1);
            self.cell_of.push(cell as u32);
            self.starts[cell + 1] += 1;
        }
        for cell in 0..cells {
            self.starts[cell + 1] += self.starts[cell];
        }
        self.next.copy_from_slice(&self.starts[..cells]);
        self.positions_sorted.resize(particles, 0.0);
        self.velocities_sorted.resize(particles, [0.0; 3]);
        self.gases_sorted.resize(self.gases.len(), 0);
        for (particle, &cell) in self.cell_of.iter().enumerate() {
            let place = self.next[cell as usize];
            self.positions_sorted[place] = self.positions[particle];
            self.velocities_sorted[place] = self.velocities[particle];
            if let Some(&gas) = self.gases.get(particle) {
                self.gases_sorted[place] = gas;
            }
            self.next[cell as usize] += 1;
        }
        std::mem::swap(&mut self.positions, &mut self.positions_sorted);
        std::mem::swap(&mut self.velocities, &mut self.velocities_sorted);
        std::mem::swap(&mut self.gases, &mut self.gases_sorted);
    }
}

/// What a wall does with a particle that hits it: the velocity it came
/// with is replaced by the one it leaves with, and the wall is given the
/// difference. `into_the_gas` is the direction of the normal of the wall
/// along x: 1 for the wall at `x = 0`, and -1 for the other. `mass` is
/// the mass of the molecule: one, but in a mixture.
fn send_back(
    wall: &Wall,
    into_the_gas: f64,
    mass: f64,
    velocity: &mut Vector,
    exchange: &mut Exchange,
    rng: &mut Rng,
) {
    let came = *velocity;
    match wall {
        Wall::Specular => velocity[0] = -velocity[0],
        Wall::Diffuse(wall) => {
            let beam = wall
                .beam
                .filter(|beam| beam.share > 0.0 && rng.uniform() < beam.share);
            if let Some(beam) = beam {
                exchange.beams += 1;
                *velocity = [
                    into_the_gas * beam.speed,
                    beam.spread * rng.normal(),
                    beam.spread * rng.normal(),
                ];
            } else {
                // Of the gas at the wall, the particles that leave it in a
                // given time are the fast ones more often than the slow:
                // the component into the gas has the density v e^{-v²/2T}.
                let width = (wall.temperature / mass).sqrt();
                let into = width * (-2.0 * math::ln(1.0 - rng.uniform())).sqrt();
                *velocity = [
                    into_the_gas * into,
                    wall.velocity[0] + width * rng.normal(),
                    wall.velocity[1] + width * rng.normal(),
                ];
            }
        }
    }
    exchange.hits += 1;
    for axis in 0..3 {
        exchange.momentum[axis] += mass * (came[axis] - velocity[axis]);
    }
    exchange.energy += 0.5 * mass * (dot(came, came) - dot(*velocity, *velocity));
}
