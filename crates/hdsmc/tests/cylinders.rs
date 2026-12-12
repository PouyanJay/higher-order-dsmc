//! The checks on the gas between two cylinders: the free flight, the
//! walls, the sorting into cells, and the collisions cell by cell, each
//! against an answer that is known exactly.

mod common;

use common::{assert_close, assert_measured};
use hdsmc::cylinders::{Cylinder, Cylinders, Density, Ends, Shape, Shells, Side, Splitting, Walls};
use hdsmc::gas::{GasModel, MaxwellMolecules};
use hdsmc::random::Rng;
use hdsmc::step::{Cell, CollisionStep, Report, StepError};
use hdsmc::vector::{Vector, dot};
use hdsmc::{Carry, HDsmc};
use std::f64::consts::PI;

/// A collision step that makes no collision, and writes down what it was
/// handed: the velocities and the number density of each cell, and how
/// often it has been handed the memory of that cell.
#[derive(Default)]
struct Nothing {
    handed: Vec<Vec<Vector>>,
    densities: Vec<f64>,
    times: Vec<usize>,
}

impl CollisionStep for Nothing {
    type Memory = usize;

    fn collide<G: GasModel + ?Sized>(
        &mut self,
        cell: Cell<'_>,
        memory: &mut usize,
        _time_step: f64,
        _gas: &G,
        _rng: &mut Rng,
    ) -> Result<Report, StepError> {
        self.handed.push(cell.velocities.to_vec());
        self.densities.push(cell.number_density);
        self.times.push(*memory);
        *memory += 1;
        Ok(Report::default())
    }
}

fn shape(inner_radius: f64, outer_radius: f64, height: f64, shells: usize, layers: usize) -> Shape {
    Shape {
        inner_radius,
        outer_radius,
        height,
        shells,
        layers,
        spacing: Shells::EqualWidth,
    }
}

fn volume_of(shape: &Shape) -> f64 {
    PI * (shape.outer_radius.powi(2) - shape.inner_radius.powi(2)) * shape.height
}

const MIRRORS: Walls = Walls {
    inner: Cylinder::Specular,
    outer: Cylinder::Specular,
    ends: Ends::Mirrors,
};

fn walls_at_rest(ends: Ends) -> Walls {
    Walls {
        inner: Cylinder::at_rest(1.0),
        outer: Cylinder::at_rest(1.0),
        ends,
    }
}

/// A domain with `particles` particles of a gas at rest at unit
/// temperature and unit number density.
fn gas_between<M: Default + Clone>(
    shape: Shape,
    walls: Walls,
    particles: usize,
    rng: &mut Rng,
) -> Cylinders<M> {
    let mut cylinders = Cylinders::new(shape, walls, volume_of(&shape) / particles as f64);
    cylinders.fill(particles, |_, _| ([0.0; 3], 1.0), rng);
    cylinders
}

fn mean_over(cells: impl Iterator<Item = usize>, of: impl Fn(usize) -> f64) -> f64 {
    let (sum, count) = cells.fold((0.0, 0.0), |(sum, count), cell| {
        (sum + of(cell), count + 1.0)
    });
    sum / count
}

/// The angular momentum about the axis and the energy of all the particles.
fn angular_momentum_and_energy<M: Default + Clone>(cylinders: &Cylinders<M>) -> (f64, f64) {
    let mut angular_momentum = 0.0;
    let mut energy = 0.0;
    for (radius, velocity) in cylinders.radii().iter().zip(cylinders.velocities()) {
        angular_momentum += radius * velocity[1];
        energy += 0.5 * dot(*velocity, *velocity);
    }
    (angular_momentum, energy)
}

#[test]
fn the_cells_are_rings_of_the_volumes_that_their_radii_give() {
    for spacing in [Shells::EqualWidth, Shells::EqualVolume] {
        let shape = Shape {
            spacing,
            ..shape(2.0, 5.0, 3.0, 6, 4)
        };
        let cylinders: Cylinders<Carry> = Cylinders::new(shape, MIRRORS, 1.0);
        assert_eq!(cylinders.cells(), 24);
        assert_close(cylinders.volume(), PI * 21.0 * 3.0, 1e-12);
        let edges = cylinders.edges();
        assert_eq!(edges.len(), 7);
        assert_close(edges[0], 2.0, 0.0);
        assert_close(edges[6], 5.0, 0.0);
        let mut all = 0.0;
        for layer in 0..4 {
            for shell in 0..6 {
                let cell = cylinders.cell(shell, layer);
                let ring = PI * (edges[shell + 1].powi(2) - edges[shell].powi(2)) * 0.75;
                assert_close(cylinders.volume_of(cell), ring, 1e-12);
                all += cylinders.volume_of(cell);
                // The middle of a cell is in it.
                let (radius, height) = (cylinders.radius_of(shell), cylinders.height_of(layer));
                assert_eq!(cylinders.cell_of(radius, height), cell);
                assert_eq!(cylinders.shell_of(radius), shell);
                assert_eq!(cylinders.layer_of(height), layer);
            }
        }
        assert_close(all, cylinders.volume(), 1e-10);
        match spacing {
            Shells::EqualWidth => assert_close(edges[3], 3.5, 1e-14),
            Shells::EqualVolume => {
                assert_close(cylinders.volume_of(0), cylinders.volume_of(5), 1e-12);
                assert_close(edges[3], (4.0_f64 + 10.5).sqrt(), 1e-14);
            }
        }
        // The cylinders and the ends are in the cells next to them.
        assert_eq!(cylinders.cell_of(2.0, 0.0), 0);
        assert_eq!(cylinders.cell_of(5.0, 3.0), 23);
    }
}

#[test]
fn free_flight_is_a_straight_line() {
    // No inner cylinder, and an outer one too far to reach: a particle
    // that passes the axis at a distance, written again in the plane
    // across the axis.
    let shape = shape(0.0, 100.0, 50.0, 100, 1);
    let mut rng = Rng::new(1);
    let (radius, height, velocity) = (3.0, 7.0, [-1.2, 0.7, 0.4]);
    for steps in [1_usize, 7, 40] {
        let mut cylinders: Cylinders<Carry> = Cylinders::new(shape, MIRRORS, 1.0);
        cylinders.add(radius, height, velocity);
        let time = 6.0;
        for _ in 0..steps {
            cylinders.drift(time / steps as f64, &mut rng);
        }
        // In the plane: from (3, 0) with (-1.2, 0.7).
        let (x, y): (f64, f64) = (radius + velocity[0] * time, velocity[1] * time);
        let reached = x.hypot(y);
        assert_close(cylinders.radii()[0], reached, 1e-12);
        assert_close(cylinders.heights()[0], height + velocity[2] * time, 1e-12);
        let after = cylinders.velocities()[0];
        // Along the radius and around the axis of the new place.
        assert_close(
            after[0],
            (velocity[0] * x + velocity[1] * y) / reached,
            1e-12,
        );
        assert_close(
            after[1],
            (velocity[1] * x - velocity[0] * y) / reached,
            1e-12,
        );
        assert_close(after[2], velocity[2], 0.0);
        // The angular momentum and the energy are kept.
        assert_close(reached * after[1], radius * velocity[1], 1e-12);
        assert_close(dot(after, after), dot(velocity, velocity), 1e-12);
        // It began in the shell 3 and ended in the shell 5, having been
        // nearer the axis in between: the two surfaces between them were
        // crossed outwards once each, and no other on the whole.
        assert_eq!(cylinders.shell_of(reached), 5);
        for face in 0..=100 {
            let crossed = cylinders.crossed(face);
            let outwards = if face == 4 || face == 5 { 1.0 } else { 0.0 };
            assert_close(crossed.particles, outwards, 0.0);
            assert_close(crossed.angular_momentum, outwards * 2.1, 1e-12);
            assert_close(crossed.axial_momentum, outwards * 0.4, 1e-12);
            assert_close(
                crossed.energy,
                outwards * 0.5 * dot(velocity, velocity),
                1e-12,
            );
        }
    }
}

#[test]
fn free_flight_wraps_at_periodic_ends_and_folds_at_mirrors() {
    let mut rng = Rng::new(2);
    let shape = shape(0.0, 100.0, 2.0, 1, 4);
    // From the height 0.5, a flight of 5.1 upwards and one downwards.
    for (ends, upwards, downwards) in [
        // 5.6 is 1.6 two periods on, and -4.6 is 1.4 three periods back.
        (Ends::Periodic, (1.6, 1.7), (1.4, -1.7)),
        // Upwards it is folded at 2 and at 0, and goes up again. Downwards
        // it is folded at 0, at 2 and at 0, and goes up.
        (Ends::Mirrors, (1.6, 1.7), (0.6, 1.7)),
    ] {
        let walls = Walls { ends, ..MIRRORS };
        for (along, (height, after)) in [(1.7, upwards), (-1.7, downwards)] {
            let mut cylinders: Cylinders<Carry> = Cylinders::new(shape, walls, 1.0);
            cylinders.add(1.0, 0.5, [0.0, 0.0, along]);
            cylinders.drift(3.0, &mut rng);
            assert_close(cylinders.heights()[0], height, 1e-12);
            assert_close(cylinders.velocities()[0][2], after, 0.0);
            assert_close(cylinders.radii()[0], 1.0, 0.0);
        }
    }
}

#[test]
fn mirrors_keep_the_energy_and_the_angular_momentum_of_every_particle() {
    let shape = shape(2.0, 3.0, 1.5, 5, 3);
    let particles = 2_000;
    let mut rng = Rng::new(3);
    let mut cylinders: Cylinders<Carry> = gas_between(shape, MIRRORS, particles, &mut rng);
    // Each particle is known by its energy, which no mirror changes.
    let before: Vec<(f64, f64)> = cylinders
        .radii()
        .iter()
        .zip(cylinders.velocities())
        .map(|(radius, velocity)| (dot(*velocity, *velocity), radius * velocity[1]))
        .collect();
    let time = 12.0;
    for _ in 0..30 {
        cylinders.drift(time / 30.0, &mut rng);
    }
    for ((radius, height), (velocity, (energy, angular_momentum))) in cylinders
        .radii()
        .iter()
        .zip(cylinders.heights())
        .zip(cylinders.velocities().iter().zip(&before))
    {
        assert!((2.0..=3.0).contains(radius) && (0.0..=1.5).contains(height));
        assert_close(dot(*velocity, *velocity), *energy, 1e-10);
        assert_close(radius * velocity[1], *angular_momentum, 1e-10);
    }
    // A mirror is given twice the momentum of what hits it, and no torque
    // and no heat: the pressure n T on each cylinder, over its area.
    let per_particle = cylinders.molecules_per_particle();
    for (side, radius, outwards) in [(Side::Inner, 2.0, -1.0), (Side::Outer, 3.0, 1.0)] {
        let exchange = cylinders.exchange(side);
        let area = 2.0 * PI * radius * 1.5;
        let pressure = outwards * exchange.radial_momentum * per_particle / (area * time);
        assert_close(pressure, 1.0, 0.05);
        assert_close(exchange.angular_momentum, 0.0, 1e-9);
        assert_close(exchange.energy, 0.0, 1e-9);
        // The hits of the layers add up to those of the cylinder.
        let hits: u64 = (0..3)
            .map(|layer| cylinders.exchange_in(side, layer).hits)
            .sum();
        assert_eq!(hits, exchange.hits);
    }
}

#[test]
fn a_particle_that_touches_a_mirror_without_speed_towards_it_slides_along_it() {
    let mut rng = Rng::new(4);
    let mut cylinders: Cylinders<Carry> = Cylinders::new(shape(1.0, 2.0, 1.0, 2, 1), MIRRORS, 1.0);
    cylinders.add(2.0, 0.5, [0.0, 1.0, 0.0]);
    cylinders.drift(3.0, &mut rng);
    assert_close(cylinders.radii()[0], 2.0, 0.0);
    assert_eq!(cylinders.velocities()[0], [0.0, 1.0, 0.0]);
}

#[test]
fn a_step_is_handed_the_particles_of_each_cell_and_the_memory_of_that_cell() {
    let shape = Shape {
        spacing: Shells::EqualVolume,
        ..shape(1.0, 4.0, 2.0, 5, 3)
    };
    let mut rng = Rng::new(5);
    let per_particle = 0.25;
    let mut cylinders: Cylinders<usize> = Cylinders::new(shape, MIRRORS, per_particle);
    // The velocity of a particle says which cell it is in.
    for _ in 0..600 {
        let radius = 1.0 + 3.0 * rng.uniform();
        let height = 2.0 * rng.uniform();
        let cell = cylinders.cell_of(radius, height) as f64;
        cylinders.add(radius, height, [cell, radius, height]);
    }
    let gas = MaxwellMolecules::new(1.0);
    let mut step = Nothing::default();
    for _ in 0..3 {
        cylinders.collide(&mut step, &gas, 0.1, &mut rng).unwrap();
    }
    assert_eq!(step.handed.len(), 3 * 15);
    let mut seen = 0;
    for (handed, (cell_velocities, times)) in step.handed.iter().zip(&step.times).enumerate() {
        let cell = handed % 15;
        assert_eq!(*times, handed / 15);
        assert!(cell_velocities.iter().all(|v| v[0] == cell as f64));
        // The number density of the cell, from its own volume.
        assert_close(
            step.densities[handed],
            cell_velocities.len() as f64 * per_particle / cylinders.volume_of(cell),
            1e-12,
        );
        if handed < 15 {
            seen += cell_velocities.len();
        }
    }
    assert_eq!(seen, 600);
    // The radii and the heights went with the velocities.
    for ((radius, height), velocity) in cylinders
        .radii()
        .iter()
        .zip(cylinders.heights())
        .zip(cylinders.velocities())
    {
        assert_eq!([*radius, *height], [velocity[1], velocity[2]]);
    }
}

#[test]
fn a_gas_at_the_temperature_of_its_walls_stays_as_it_is() {
    // No collisions: the walls alone must keep the gas a gas at rest, as
    // dense in every shell as in the others.
    let particles = 60_000;
    let time = 30.0;
    for spacing in [Shells::EqualWidth, Shells::EqualVolume] {
        let shape = Shape {
            spacing,
            ..shape(1.0, 3.0, 2.0, 8, 2)
        };
        let (mut hits, mut pressure, mut temperature, mut inner_shell, mut outer_shell) =
            (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for seed in 0..8 {
            let mut rng = Rng::new(100 + seed);
            let mut cylinders: Cylinders<Carry> =
                gas_between(shape, walls_at_rest(Ends::Periodic), particles, &mut rng);
            let mut profile = cylinders.profile();
            for _ in 0..200 {
                cylinders.drift(time / 200.0, &mut rng);
                cylinders.sample(&mut profile);
            }
            let per_particle = cylinders.molecules_per_particle();
            for (side, radius, outwards) in [(Side::Inner, 1.0, -1.0), (Side::Outer, 3.0, 1.0)] {
                let exchange = cylinders.exchange(side);
                let over = per_particle / (2.0 * PI * radius * 2.0 * time);
                hits.push(exchange.hits as f64 * over);
                pressure.push(outwards * exchange.radial_momentum * over);
                // A wall at rest at the temperature of the gas is given no
                // torque, no force along the axis and no heat, but for the
                // noise.
                assert!(exchange.angular_momentum.abs() * over < 0.05);
                assert!(exchange.axial_momentum.abs() * over < 0.03);
                assert!(exchange.energy.abs() * over < 0.04);
            }
            temperature.push(mean_over(0..16, |cell| profile.temperature(cell)));
            inner_shell.push(0.5 * (profile.number_density(0) + profile.number_density(8)));
            outer_shell.push(0.5 * (profile.number_density(7) + profile.number_density(15)));
            assert_eq!(cylinders.radii().len(), particles);
            assert!(cylinders.radii().iter().all(|r| (1.0..=3.0).contains(r)));
            assert!(cylinders.heights().iter().all(|z| (0.0..=2.0).contains(z)));
        }
        // The molecules that hit a unit of area in a unit of time: n √(T/2π).
        assert_measured(&hits, (1.0 / (2.0 * PI)).sqrt(), 2e-3);
        // The pressure, n T.
        assert_measured(&pressure, 1.0, 3e-3);
        assert_measured(&temperature, 1.0, 2e-3);
        assert_measured(&inner_shell, 1.0, 6e-3);
        assert_measured(&outer_shell, 1.0, 4e-3);
    }
}

/// A particle of the gas that turns with two cylinders as one body, at the
/// rate `turning`, at unit temperature: denser farther out, as
/// `e^{ω² r² / 2}`, and moving around the axis at `ω r`.
fn of_the_gas_that_turns_as_one_body(
    shape: &Shape,
    turning: f64,
    rng: &mut Rng,
) -> (f64, f64, Vector) {
    let (inner, outer) = (shape.inner_radius, shape.outer_radius);
    loop {
        let radius = (inner * inner + (outer * outer - inner * inner) * rng.uniform()).sqrt();
        let share = (0.5 * turning * turning * (radius * radius - outer * outer)).exp();
        if rng.uniform() < share {
            let velocity = [rng.normal(), turning * radius + rng.normal(), rng.normal()];
            return (radius, shape.height * rng.uniform(), velocity);
        }
    }
}

#[test]
fn a_gas_that_turns_with_both_cylinders_as_one_body_stays_so() {
    // With no collisions and with them: no torque on either cylinder, the
    // gas at the speed of a solid body, and denser farther out by the law
    // of a centrifuge.
    //
    // The shells are thin. Two particles that collide are at two radii, and
    // a collision of the gas of a solid body takes a little angular
    // momentum from it, as the square of the thickness of a shell. With
    // shells five times thicker the outer cylinder is seen to drive the
    // gas: each particle that hits it takes 0.0012 ± 0.0001 of its radius
    // in angular momentum with it.
    let shape = shape(1.0, 2.5, 1.0, 30, 1);
    let turning = 0.6;
    let walls = Walls {
        inner: Cylinder::turning(1.0, turning * 1.0),
        outer: Cylinder::turning(1.0, turning * 2.5),
        ends: Ends::Mirrors,
    };
    let particles = 30_000;
    let gas = MaxwellMolecules::new(1.0);
    for with_collisions in [false, true] {
        let (mut torques, mut rates, mut denser, mut temperature) =
            (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for seed in 0..8 {
            let mut rng = Rng::new(200 + seed);
            let mut cylinders: Cylinders<Carry> =
                Cylinders::new(shape, walls, volume_of(&shape) / particles as f64)
                    .with_density(Density::LessOne);
            for _ in 0..particles {
                let (radius, height, velocity) =
                    of_the_gas_that_turns_as_one_body(&shape, turning, &mut rng);
                cylinders.add(radius, height, velocity);
            }
            let mut step = HDsmc::of_order(2);
            let mut profile = cylinders.profile();
            for _ in 0..400 {
                if with_collisions {
                    cylinders
                        .advance(&mut step, &gas, 0.1, Splitting::Strang, &mut rng)
                        .unwrap();
                } else {
                    cylinders.drift(0.1, &mut rng);
                }
                cylinders.sample(&mut profile);
            }
            // The torque on each cylinder, for each particle that hits it
            // and each unit of its radius.
            for (side, radius) in [(Side::Inner, 1.0), (Side::Outer, 2.5)] {
                let exchange = cylinders.exchange(side);
                torques.push(exchange.angular_momentum / (exchange.hits as f64 * radius));
            }
            for shell in 0..30 {
                let radius = cylinders.radius_of(shell);
                rates.push(profile.velocity(shell)[1] / radius);
            }
            denser.push(profile.number_density(29) / profile.number_density(0));
            temperature.push(mean_over(0..30, |cell| profile.temperature(cell)));
            if with_collisions {
                assert!(cylinders.tally().collisions > 100_000);
            }
        }
        assert_measured(&torques, 0.0, 3e-3);
        let rate = rates.iter().sum::<f64>() / rates.len() as f64;
        assert_close(rate, turning, 0.005 * turning);
        // The mean density of the outermost shell over that of the
        // innermost: the law of a centrifuge, over the two shells.
        let of_a_shell = |from: f64, to: f64| {
            let law = |r: f64| (0.5 * turning * turning * r * r).exp();
            (law(to) - law(from)) / (to * to - from * from)
        };
        assert_measured(&denser, of_a_shell(2.45, 2.5) / of_a_shell(1.0, 1.05), 1e-2);
        // The temperature of a shell has in it the spread of the speeds of
        // a solid body across the shell, ω² Δr² / 12 in one of the three.
        assert_measured(
            &temperature,
            1.0 + turning * turning * 0.05 * 0.05 / 36.0,
            3e-3,
        );
    }
}

#[test]
fn free_molecules_between_two_cylinders_carry_the_torque_and_the_heat_of_the_theory() {
    // No collisions. A molecule that leaves the inner cylinder goes
    // straight to the outer one, with the angular momentum and the energy
    // that the inner one gave it; one that reaches the inner cylinder comes
    // straight from the outer one. So for each molecule that hits the
    // inner cylinder, the gas carries outwards the angular momentum R₁ U
    // and the energy 2 T₁ + U²/2 - 2 T₂, across every surface between.
    let shape = shape(1.5, 2.5, 1.0, 5, 2);
    let (speed, inner_temperature, outer_temperature) = (0.4, 1.3, 0.8);
    let walls = Walls {
        inner: Cylinder::turning(inner_temperature, speed),
        outer: Cylinder::at_rest(outer_temperature),
        ends: Ends::Periodic,
    };
    let particles = 40_000;
    let (mut torque_by_the_faces, mut torque_on_the_outer, mut torque_on_the_inner) =
        (Vec::new(), Vec::new(), Vec::new());
    let (mut heat_by_the_faces, mut heat_to_the_outer, mut heat_to_the_inner) =
        (Vec::new(), Vec::new(), Vec::new());
    let mut flow = Vec::new();
    for seed in 0..8 {
        let mut rng = Rng::new(300 + seed);
        let mut cylinders: Cylinders<Carry> = gas_between(shape, walls, particles, &mut rng);
        // The gas that it is filled with is not the steady one: let it
        // settle, which takes a few flights across the gap.
        for _ in 0..100 {
            cylinders.drift(0.2, &mut rng);
        }
        cylinders.clear_counts();
        for _ in 0..400 {
            cylinders.drift(0.1, &mut rng);
        }
        let hits = cylinders.exchange(Side::Inner).hits as f64;
        let torque = 1.5 * speed;
        let heat = 2.0 * inner_temperature + 0.5 * speed * speed - 2.0 * outer_temperature;
        let over_the_faces = |of: &dyn Fn(usize) -> f64| (1..5).map(of).sum::<f64>() / 4.0;
        torque_by_the_faces
            .push(over_the_faces(&|face| cylinders.crossed(face).angular_momentum) / hits - torque);
        torque_on_the_outer.push(cylinders.exchange(Side::Outer).angular_momentum / hits - torque);
        torque_on_the_inner.push(cylinders.exchange(Side::Inner).angular_momentum / hits + torque);
        heat_by_the_faces
            .push(over_the_faces(&|face| cylinders.crossed(face).energy) / hits - heat);
        heat_to_the_outer.push(cylinders.exchange(Side::Outer).energy / hits - heat);
        heat_to_the_inner.push(cylinders.exchange(Side::Inner).energy / hits + heat);
        // No gas flows from one cylinder to the other.
        flow.push(over_the_faces(&|face| cylinders.crossed(face).particles) / hits);
    }
    assert_measured(&torque_by_the_faces, 0.0, 5e-3);
    assert_measured(&torque_on_the_outer, 0.0, 5e-3);
    assert_measured(&torque_on_the_inner, 0.0, 5e-3);
    assert_measured(&heat_by_the_faces, 0.0, 1e-2);
    assert_measured(&heat_to_the_outer, 0.0, 1e-2);
    assert_measured(&heat_to_the_inner, 0.0, 1e-2);
    assert_measured(&flow, 0.0, 3e-3);
}

#[test]
fn collisions_between_mirrors_keep_the_energy() {
    let mut rng = Rng::new(6);
    let shape = shape(4.0, 6.0, 2.0, 10, 4);
    let mut cylinders: Cylinders<Carry> = gas_between(shape, MIRRORS, 8_000, &mut rng);
    let (angular_momentum, energy) = angular_momentum_and_energy(&cylinders);
    let gas = MaxwellMolecules::new(1.0);
    let mut step = HDsmc::of_order(2);
    for _ in 0..200 {
        cylinders
            .advance(&mut step, &gas, 0.02, Splitting::Strang, &mut rng)
            .unwrap();
    }
    assert_close(cylinders.time(), 4.0, 1e-9);
    assert!(cylinders.tally().collisions > 1000);
    assert_eq!(cylinders.tally().steps, 200 * 40);
    let (angular_momentum_after, energy_after) = angular_momentum_and_energy(&cylinders);
    assert_close(energy_after, energy, 1e-7);
    // Two particles that collide are at two radii, and their collision
    // keeps the momentum around the axis of the two and not their angular
    // momentum. What is lost and won so has no mean: it is a small part of
    // the angular momentum that the particles have one by one, which is
    // some 5 for each of the 8000.
    assert!((angular_momentum_after - angular_momentum).abs() < 60.0);
}

#[test]
fn a_gas_in_equilibrium_is_left_so_by_the_collisions_of_its_cells() {
    // With collisions, with each of the number densities, by both
    // splittings, with shells of both kinds: the gas stays at rest, even,
    // and at the temperature of the walls.
    let cases = [
        (Shells::EqualWidth, Density::OfTheStep, Splitting::InTurn),
        (Shells::EqualWidth, Density::LessOne, Splitting::Strang),
        (
            Shells::EqualVolume,
            Density::Averaged { steps: 50.0 },
            Splitting::InTurn,
        ),
        (Shells::EqualVolume, Density::LessOne, Splitting::Strang),
    ];
    let gas = MaxwellMolecules::new(1.0);
    for (case, (spacing, density, splitting)) in cases.into_iter().enumerate() {
        let shape = Shape {
            spacing,
            ..shape(3.0, 9.0, 4.0, 10, 2)
        };
        let (mut inner, mut outer, mut temperature, mut stress, mut heat, mut torque) = (
            Vec::new(),
            Vec::new(),
            Vec::new(),
            Vec::new(),
            Vec::new(),
            Vec::new(),
        );
        for seed in 0..6 {
            let mut rng = Rng::new(400 + 10 * case as u64 + seed);
            let mut cylinders: Cylinders<Carry> =
                gas_between(shape, walls_at_rest(Ends::Mirrors), 8_000, &mut rng);
            cylinders = cylinders.with_density(density);
            let mut step = HDsmc::of_order(2);
            let mut profile = cylinders.profile();
            for _ in 0..400 {
                cylinders
                    .advance(&mut step, &gas, 0.2, splitting, &mut rng)
                    .unwrap();
                cylinders.sample(&mut profile);
            }
            let shell = |shell: usize| {
                0.5 * (profile.number_density(shell) + profile.number_density(10 + shell))
            };
            inner.push(0.5 * (shell(0) + shell(1)));
            outer.push(0.5 * (shell(8) + shell(9)));
            temperature.push(mean_over(0..20, |cell| profile.temperature(cell)));
            stress.push(mean_over(0..20, |cell| profile.shear_stress(cell)));
            heat.push(mean_over(0..20, |cell| profile.heat_flux(cell)));
            let exchange = cylinders.exchange(Side::Outer);
            torque.push(exchange.angular_momentum / (exchange.hits as f64 * 9.0));
            assert!(cylinders.tally().check().is_ok(), "{:?}", cylinders.tally());
        }
        assert_measured(&inner, 1.0, 8e-3);
        assert_measured(&outer, 1.0, 6e-3);
        assert_measured(&temperature, 1.0, 8e-3);
        assert_measured(&stress, 0.0, 3e-3);
        assert_measured(&heat, 0.0, 5e-3);
        assert_measured(&torque, 0.0, 4e-3);
    }
}

#[test]
fn a_cell_that_is_refused_is_named() {
    let mut rng = Rng::new(7);
    let mut cylinders: Cylinders<Carry> =
        gas_between(shape(1.0, 3.0, 1.0, 4, 2), MIRRORS, 800, &mut rng);
    let gas = MaxwellMolecules::new(1.0);
    // The second order takes ζ = 2/3 at most, and this step asks for 1.
    let mut step = HDsmc::of_order(2);
    let refused = cylinders
        .collide(&mut step, &gas, 1.0, &mut rng)
        .unwrap_err();
    assert_eq!(refused.cell, 0);
    assert!(matches!(refused.why, StepError::StepTooLong { .. }));
    assert!(refused.to_string().contains("cell 0"));
}

#[test]
fn a_gas_fills_a_cylinder_to_its_axis() {
    // No inner cylinder: the particles pass the axis, and the gas stays
    // even and at the temperature of the wall, with collisions.
    let shape = Shape {
        spacing: Shells::EqualVolume,
        ..shape(0.0, 4.0, 2.0, 8, 1)
    };
    let gas = MaxwellMolecules::new(1.0);
    let (mut at_the_axis, mut at_the_wall, mut temperature) = (Vec::new(), Vec::new(), Vec::new());
    for seed in 0..6 {
        let mut rng = Rng::new(500 + seed);
        let mut cylinders: Cylinders<Carry> =
            gas_between(shape, walls_at_rest(Ends::Periodic), 8_000, &mut rng);
        cylinders = cylinders.with_density(Density::LessOne);
        let mut step = HDsmc::of_order(2);
        let mut profile = cylinders.profile();
        for _ in 0..400 {
            cylinders
                .advance(&mut step, &gas, 0.2, Splitting::InTurn, &mut rng)
                .unwrap();
            cylinders.sample(&mut profile);
        }
        at_the_axis.push(profile.number_density(0));
        at_the_wall.push(profile.number_density(7));
        temperature.push(mean_over(0..8, |cell| profile.temperature(cell)));
        assert_eq!(cylinders.exchange(Side::Inner).hits, 0);
        assert!(cylinders.radii().iter().all(|r| (0.0..=4.0).contains(r)));
    }
    assert_measured(&at_the_axis, 1.0, 6e-3);
    assert_measured(&at_the_wall, 1.0, 6e-3);
    assert_measured(&temperature, 1.0, 8e-3);
}
