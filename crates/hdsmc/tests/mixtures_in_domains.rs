//! The checks on a mixture of gases in the two domains: the gas of a
//! particle goes with it, the walls send each gas back at their own
//! temperature, and a mixture in equilibrium, at rest between two planes
//! or turning with a cylinder, stays as it is.

mod common;

use common::{assert_close, assert_measured};
use hdsmc::cylinders::{self, Cylinder, Cylinders, Shape, Shells};
use hdsmc::gas::{GasModel, MaxwellMolecules, Mixture};
use hdsmc::planes::{self, DiffuseWall, Planes, Wall};
use hdsmc::random::Rng;
use hdsmc::step::{Cell, CollisionStep, Report, StepError};
use hdsmc::vector::Vector;
use hdsmc::{Carry, HDsmc};
use std::f64::consts::PI;

/// A collision step that makes no collision, and looks at what it is
/// handed: every particle is to carry the name of its gas in its velocity
/// along the third axis, one more than the gas.
#[derive(Default)]
struct Named {
    particles: usize,
}

impl CollisionStep for Named {
    type Memory = ();

    fn collide<G: GasModel + ?Sized>(
        &mut self,
        cell: Cell<'_>,
        _memory: &mut (),
        _time_step: f64,
        _gas: &G,
        _rng: &mut Rng,
    ) -> Result<Report, StepError> {
        assert_eq!(cell.gases.len(), cell.velocities.len());
        for (velocity, &gas) in cell.velocities.iter().zip(cell.gases) {
            assert_eq!(velocity[2], gas as f64 + 1.0);
        }
        self.particles += cell.velocities.len();
        Ok(Report::default())
    }
}

const MASSES: [f64; 2] = [1.8, 0.2];

fn maxwell() -> Mixture<MaxwellMolecules> {
    Mixture::of_two(
        MASSES,
        [MaxwellMolecules::new(0.8), MaxwellMolecules::new(0.8)],
        MaxwellMolecules::new(1.2),
    )
}

/// A velocity of the gas `gas` at the temperature `temperature`.
fn thermal(gas: usize, temperature: f64, rng: &mut Rng) -> Vector {
    let width = (temperature / MASSES[gas]).sqrt();
    [
        width * rng.normal(),
        width * rng.normal(),
        width * rng.normal(),
    ]
}

#[test]
fn the_gas_of_a_particle_goes_with_it_between_two_planes() {
    let mut rng = Rng::new(1);
    let ends = planes::Ends::Walls(Wall::Specular, Wall::Specular);
    let mut planes: Planes<()> = Planes::new(4.0, 16, ends, 1.0).of_gases(&MASSES);
    for particle in 0..4000 {
        let gas = particle % 3 % 2;
        let velocity = [rng.normal(), rng.normal(), gas as f64 + 1.0];
        planes.add_of_gas(gas, 4.0 * rng.uniform(), velocity);
    }
    let mut step = Named::default();
    for _ in 0..50 {
        planes
            .advance(
                &mut step,
                &maxwell(),
                0.3,
                planes::Splitting::Strang,
                &mut rng,
            )
            .unwrap();
    }
    assert_eq!(step.particles, 50 * 4000);
    assert_eq!(planes.gases().len(), 4000);
    assert_eq!(planes.masses(), MASSES);
    // And one gas has no names.
    let one: Planes<()> = Planes::new(4.0, 16, ends, 1.0);
    assert!(one.gases().is_empty() && one.masses().is_empty());
}

#[test]
fn the_gas_of_a_particle_goes_with_it_between_two_cylinders() {
    let mut rng = Rng::new(2);
    let shape = Shape {
        inner_radius: 0.5,
        outer_radius: 2.0,
        height: 1.0,
        shells: 8,
        layers: 3,
        spacing: Shells::EqualWidth,
    };
    let walls = cylinders::Walls {
        inner: Cylinder::Specular,
        outer: Cylinder::Specular,
        ends: cylinders::Ends::Periodic,
    };
    let mut cylinders: Cylinders<()> = Cylinders::new(shape, walls, 1.0).of_gases(&MASSES);
    for particle in 0..4000 {
        let gas = particle % 3 % 2;
        let velocity = [rng.normal(), rng.normal(), gas as f64 + 1.0];
        cylinders.add_of_gas(gas, 0.5 + 1.5 * rng.uniform(), rng.uniform(), velocity);
    }
    let mut step = Named::default();
    for _ in 0..50 {
        cylinders
            .advance(
                &mut step,
                &maxwell(),
                0.3,
                cylinders::Splitting::Strang,
                &mut rng,
            )
            .unwrap();
    }
    assert_eq!(step.particles, 50 * 4000);
    assert_eq!(cylinders.gases().len(), 4000);
}

#[test]
fn a_mixture_at_the_temperature_of_its_walls_stays_as_it_is() {
    // Between two planes at the temperature 2, with collisions and
    // without: each gas keeps the temperature of the walls, which a wall
    // that sent a heavy molecule back as fast as a light one would not
    // leave it, and the walls bear the pressure n kT of the two gases.
    let temperature = 2.0;
    let wall = Wall::Diffuse(DiffuseWall::at_rest(temperature));
    let particles = 40_000;
    let (length, cells) = (5.0, 10);
    for with_collisions in [false, true] {
        let (mut of_the_heavy, mut of_the_light, mut pressures, mut shares) =
            (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for seed in 0..6 {
            let mut rng = Rng::new(40 + seed);
            let mut planes: Planes<Carry> = Planes::new(
                length,
                cells,
                planes::Ends::Walls(wall, wall),
                length / particles as f64,
            )
            .of_gases(&MASSES);
            for particle in 0..particles {
                // Three of the heavy gas in ten.
                let gas = usize::from(particle % 10 >= 3);
                planes.add_of_gas(
                    gas,
                    length * rng.uniform(),
                    thermal(gas, temperature, &mut rng),
                );
            }
            let mut step = HDsmc::of_order(2);
            let mut profiles = [planes.profile(), planes.profile()];
            let (steps, time_step) = (300, 0.1);
            for _ in 0..steps {
                if with_collisions {
                    planes
                        .advance(
                            &mut step,
                            &maxwell(),
                            time_step,
                            planes::Splitting::Strang,
                            &mut rng,
                        )
                        .unwrap();
                } else {
                    planes.drift(time_step, &mut rng);
                }
                for (gas, profile) in profiles.iter_mut().enumerate() {
                    planes.sample_gas(gas, profile);
                }
            }
            if with_collisions {
                assert!(planes.tally().collisions > 100_000);
            }
            for (gas, kept) in [&mut of_the_heavy, &mut of_the_light]
                .into_iter()
                .enumerate()
            {
                let mean = (0..cells)
                    .map(|cell| profiles[gas].temperature(cell))
                    .sum::<f64>()
                    / cells as f64;
                kept.push(MASSES[gas] * mean);
            }
            shares.push(profiles[0].number_density(cells - 1) / profiles[1].number_density(0));
            // The momentum that the walls are given in a unit of time, on
            // a unit of their surface.
            let time = steps as f64 * time_step;
            for side in [planes::Side::Low, planes::Side::High] {
                let towards = if side == planes::Side::Low { -1.0 } else { 1.0 };
                pressures.push(
                    towards * planes.exchange(side).momentum[0] * planes.molecules_per_particle()
                        / time,
                );
            }
        }
        assert_measured(&of_the_heavy, temperature, 0.01 * temperature);
        assert_measured(&of_the_light, temperature, 0.01 * temperature);
        assert_measured(&pressures, temperature, 0.01 * temperature);
        assert_measured(&shares, 3.0 / 7.0, 0.01);
    }
}

/// A particle of the gas `gas` of a mixture that turns with its cylinder
/// as one body at the temperature one: denser farther out by the law of a
/// centrifuge, each gas by its own mass.
fn of_the_mixture_that_turns_as_one_body(
    gas: usize,
    outer: f64,
    turning: f64,
    rng: &mut Rng,
) -> (f64, Vector) {
    loop {
        let radius = outer * rng.uniform().sqrt();
        let share =
            (0.5 * MASSES[gas] * turning * turning * (radius * radius - outer * outer)).exp();
        if rng.uniform() < share {
            let mut velocity = thermal(gas, 1.0, rng);
            velocity[1] += turning * radius;
            return (radius, velocity);
        }
    }
}

#[test]
fn a_mixture_that_turns_with_its_cylinder_as_one_body_stays_so() {
    // A cylinder filled to its axis, with collisions and without: each
    // gas turns at the rate of the cylinder, and each is denser at the
    // wall by the law of a centrifuge with its own mass, the heavy gas
    // far more than the light.
    let (outer, shells) = (2.0, 40);
    let shape = Shape {
        inner_radius: 0.0,
        outer_radius: outer,
        height: 1.0,
        shells,
        layers: 1,
        spacing: Shells::EqualWidth,
    };
    let turning = 0.8;
    let walls = cylinders::Walls {
        inner: Cylinder::Specular,
        outer: Cylinder::turning(1.0, turning * outer),
        ends: cylinders::Ends::Periodic,
    };
    let particles = 40_000;
    // The number density of a gas in the shell from `from` to `to`, over
    // that at the axis.
    let of_a_shell = |gas: usize, from: f64, to: f64| {
        let a = 0.5 * MASSES[gas] * turning * turning;
        ((a * to * to).exp() - (a * from * from).exp()) / (a * (to * to - from * from))
    };
    let width = outer / shells as f64;
    for with_collisions in [false, true] {
        let mut rates = [Vec::new(), Vec::new()];
        let mut denser = [Vec::new(), Vec::new()];
        let mut temperatures = [Vec::new(), Vec::new()];
        for seed in 0..6 {
            let mut rng = Rng::new(60 + seed);
            let mut cylinders: Cylinders<Carry> =
                Cylinders::new(shape, walls, PI * outer * outer / particles as f64)
                    .with_density(cylinders::Density::LessOne)
                    .of_gases(&MASSES);
            for particle in 0..particles {
                let gas = particle % 2;
                let (radius, velocity) =
                    of_the_mixture_that_turns_as_one_body(gas, outer, turning, &mut rng);
                cylinders.add_of_gas(gas, radius, rng.uniform(), velocity);
            }
            let mut step = HDsmc::of_order(2);
            let mut profiles = [cylinders.profile(), cylinders.profile()];
            for _ in 0..400 {
                if with_collisions {
                    cylinders
                        .advance(
                            &mut step,
                            &maxwell(),
                            0.05,
                            cylinders::Splitting::Strang,
                            &mut rng,
                        )
                        .unwrap();
                } else {
                    cylinders.drift(0.05, &mut rng);
                }
                for (gas, profile) in profiles.iter_mut().enumerate() {
                    cylinders.sample_gas(gas, profile);
                }
            }
            if with_collisions {
                assert!(cylinders.tally().collisions > 100_000);
            }
            for gas in 0..2 {
                let profile = &profiles[gas];
                // The outer half, where a shell holds enough particles.
                for shell in shells / 2..shells {
                    rates[gas].push(profile.velocity(shell)[1] / cylinders.radius_of(shell));
                    temperatures[gas].push(MASSES[gas] * profile.temperature(shell));
                }
                // The outermost four shells over the four at a quarter of
                // the radius.
                let over = |from: usize| {
                    (from..from + 4)
                        .map(|shell| profile.particles(shell))
                        .sum::<f64>()
                };
                denser[gas].push(over(shells - 4) / over(shells / 4));
            }
        }
        for gas in 0..2 {
            let rate = rates[gas].iter().sum::<f64>() / rates[gas].len() as f64;
            assert_close(rate, turning, 0.01 * turning);
            let temperature =
                temperatures[gas].iter().sum::<f64>() / temperatures[gas].len() as f64;
            assert_close(temperature, 1.0, 0.01);
            // The particles of a ring are its number density times its
            // volume.
            let ring = |from: usize| {
                let (from, to) = (from as f64 * width, (from + 4) as f64 * width);
                of_a_shell(gas, from, to) * (to * to - from * from)
            };
            assert_measured(
                &denser[gas],
                ring(shells - 4) / ring(shells / 4),
                0.02 * ring(shells - 4) / ring(shells / 4),
            );
        }
        // The heavy gas gathers at the wall, and the light gas hardly.
        let of = |gas: usize| denser[gas].iter().sum::<f64>() / denser[gas].len() as f64;
        assert!(of(0) > 1.5 * of(1), "{} {}", of(0), of(1));
    }
}
