//! The checks on the gas between two planes: the free flight, the walls,
//! the sorting into cells, and the collisions cell by cell, each against
//! an answer that is known exactly.

mod common;

use common::{assert_close, assert_measured, mean_and_error};
use hdsmc::gas::{GasModel, HardSpheres, MaxwellMolecules};
use hdsmc::planes::{Beam, Density, DiffuseWall, Ends, Planes, Profile, Side, Splitting, Wall};
use hdsmc::random::Rng;
use hdsmc::step::{Cell, CollisionStep, Report, StepError};
use hdsmc::vector::{Vector, dot};
use hdsmc::{Carry, HDsmc};
use std::f64::consts::PI;

/// A collision step that makes no collision, and writes down what it was
/// handed: the velocities of each cell, and how often it has been handed
/// the memory of that cell.
#[derive(Default)]
struct Nothing {
    handed: Vec<Vec<Vector>>,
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
        self.times.push(*memory);
        *memory += 1;
        Ok(Report::default())
    }
}

const WALLS_AT_REST: Ends = Ends::Walls(
    Wall::Diffuse(DiffuseWall {
        temperature: 1.0,
        velocity: [0.0, 0.0],
        beam: None,
    }),
    Wall::Diffuse(DiffuseWall {
        temperature: 1.0,
        velocity: [0.0, 0.0],
        beam: None,
    }),
);

const MIRRORS: Ends = Ends::Walls(Wall::Specular, Wall::Specular);

/// A domain of the given length and number of cells, with `particles`
/// particles of a gas at rest at unit temperature and unit number density.
fn gas_between<M: Default + Clone>(
    length: f64,
    cells: usize,
    ends: Ends,
    particles: usize,
    rng: &mut Rng,
) -> Planes<M> {
    let mut planes = Planes::new(length, cells, ends, length / particles as f64);
    planes.fill(particles, |_| ([0.0; 3], 1.0), rng);
    planes
}

fn momentum_and_energy<M: Default + Clone>(planes: &Planes<M>) -> (Vector, f64) {
    let mut momentum = [0.0; 3];
    let mut energy = 0.0;
    for velocity in planes.velocities() {
        for axis in 0..3 {
            momentum[axis] += velocity[axis];
        }
        energy += 0.5 * dot(*velocity, *velocity);
    }
    (momentum, energy)
}

/// The mean over the cells `from..to` of a moment of a profile.
fn mean_over(profile: &Profile, from: usize, to: usize, of: impl Fn(usize) -> f64) -> f64 {
    assert!(to <= profile.cells());
    (from..to).map(of).sum::<f64>() / (to - from) as f64
}

#[test]
fn free_flight_wraps_at_periodic_ends_and_counts_the_faces() {
    let mut rng = Rng::new(1);
    let mut planes: Planes<Carry> = Planes::new(10.0, 10, Ends::Periodic, 1.0);
    planes.add(0.5, [1.0, 2.0, 3.0]);
    planes.add(9.5, [-0.5, 0.0, 1.0]);
    planes.drift(25.0, &mut rng);

    // 0.5 + 25 = 25.5, which is 5.5 two domains on. 9.5 - 12.5 = -3, which
    // is 7 one domain back.
    assert_close(planes.positions()[0], 5.5, 1e-12);
    assert_close(planes.positions()[1], 7.0, 1e-12);
    assert_close(planes.time(), 25.0, 0.0);

    // The first crossed the 25 faces at 1, 2, ..., 25 towards larger x:
    // the faces 1 to 5 three times and the others twice. The second came
    // back over the 12 faces at 9, 8, ..., -2: the faces 8 and 9 twice and
    // the others once. It stops at -3, on the face 7 of the domain before,
    // and a place on a face is in the cell above it.
    let mut first = [2.0_f64; 10];
    first[1..=5].iter_mut().for_each(|times| *times = 3.0);
    let mut second = [1.0_f64; 10];
    second[8] = 2.0;
    second[9] = 2.0;
    for face in 0..10 {
        let crossed = planes.crossed(face);
        assert_close(crossed.particles, first[face] - second[face], 0.0);
        assert_close(
            crossed.momentum[1],
            2.0 * first[face] - 0.0 * second[face],
            1e-12,
        );
        assert_close(
            crossed.energy,
            7.0 * first[face] - 0.625 * second[face],
            1e-12,
        );
    }
    // With periodic ends the last face is the first.
    assert_eq!(planes.crossed(10), planes.crossed(0));

    planes.clear_counts();
    assert_close(planes.crossed(3).particles, 0.0, 0.0);
}

#[test]
fn a_mirror_wall_folds_the_flight_and_is_given_twice_the_momentum() {
    let mut rng = Rng::new(2);
    let mut planes: Planes<Carry> = Planes::new(4.0, 8, MIRRORS, 1.0);
    planes.add(1.0, [1.5, 0.25, -0.5]);
    // A flight of 1.5 × 8.8 = 13.2: up to the far wall at 4 (3 of it),
    // back to 0 (4), up to 4 again (4), and back by the 2.2 left, to 1.8.
    planes.drift(8.8, &mut rng);
    assert_close(planes.positions()[0], 1.8, 1e-12);
    assert_eq!(planes.velocities()[0], [-1.5, 0.25, -0.5]);

    let high = planes.exchange(Side::High);
    let low = planes.exchange(Side::Low);
    assert_eq!((high.hits, low.hits), (2, 1));
    assert_close(high.momentum[0], 2.0 * 2.0 * 1.5, 1e-12);
    assert_close(low.momentum[0], -2.0 * 1.5, 1e-12);
    assert_eq!(
        (high.momentum[1], high.momentum[2], high.energy),
        (0.0, 0.0, 0.0)
    );

    // It began in the cell 2, from 1 to 1.5, and is now in the cell 3:
    // it has crossed the face 3 once more upwards than downwards, and
    // every other face as often one way as the other.
    assert_close(planes.crossed(3).particles, 1.0, 0.0);
    assert_close(planes.crossed(3).momentum[1], 0.25, 1e-12);
    assert_close(planes.crossed(2).particles, 0.0, 0.0);
    assert_close(planes.crossed(5).particles, 0.0, 0.0);
    // Nothing crosses a wall.
    assert_close(planes.crossed(0).particles, 0.0, 0.0);
    assert_close(planes.crossed(8).particles, 0.0, 0.0);
}

#[test]
fn a_step_is_handed_the_particles_of_each_cell_and_the_memory_of_that_cell() {
    let mut rng = Rng::new(3);
    let mut planes: Planes<usize> = Planes::new(5.0, 20, MIRRORS, 1.0);
    // Each particle is marked by its velocity: its place along y, and its
    // number along z.
    for number in 0..997 {
        let position = 5.0 * rng.uniform();
        planes.add(position, [0.0, position, number as f64]);
    }
    planes.add(5.0, [0.0, 5.0, 997.0]);
    planes.add(0.0, [0.0, 0.0, 998.0]);

    let gas = MaxwellMolecules::new(1.0);
    let mut nothing = Nothing::default();
    for _ in 0..3 {
        planes.collide(&mut nothing, &gas, 0.1, &mut rng).unwrap();
    }

    // The memory of every cell was handed out once at each step.
    assert_eq!(nothing.times.len(), 60);
    for step in 0..3 {
        assert!(
            nothing.times[20 * step..20 * (step + 1)]
                .iter()
                .all(|&times| times == step)
        );
    }
    // Every particle was handed out, in its own cell, and those of a cell
    // in the order they were added.
    let first: &[Vec<Vector>] = &nothing.handed[..20];
    assert_eq!(first.iter().map(Vec::len).sum::<usize>(), 999);
    for (cell, velocities) in first.iter().enumerate() {
        for velocity in velocities {
            assert_eq!(planes.cell_of(velocity[1]), cell);
        }
        assert!(velocities.windows(2).all(|pair| pair[0][2] < pair[1][2]));
    }
    // A particle on the far plane is in the last cell.
    assert!(first[19].iter().any(|velocity| velocity[2] == 997.0));
    assert!(first[0].iter().any(|velocity| velocity[2] == 998.0));
    // And every particle is still at its own place.
    for (position, velocity) in planes.positions().iter().zip(planes.velocities()) {
        assert_eq!(*position, velocity[1]);
    }
    // The sorting does not change what was sorted already.
    assert_eq!(&nothing.handed[..20], &nothing.handed[40..]);
}

#[test]
fn a_gas_at_the_temperature_of_its_walls_stays_as_it_is() {
    // No collisions: the walls alone must keep the gas a gas at rest.
    let length = 2.0;
    let particles = 40_000;
    let time = 20.0;
    let mut hits = Vec::new();
    let mut pressure = Vec::new();
    let mut temperature = Vec::new();
    let mut density_at_a_wall = Vec::new();
    for seed in 0..8 {
        let mut rng = Rng::new(100 + seed);
        let mut planes: Planes<Carry> = gas_between(length, 10, WALLS_AT_REST, particles, &mut rng);
        let mut profile = planes.profile();
        for _ in 0..200 {
            planes.drift(time / 200.0, &mut rng);
            planes.sample(&mut profile);
        }
        let per_particle = planes.molecules_per_particle();
        for side in [Side::Low, Side::High] {
            let exchange = planes.exchange(side);
            hits.push(exchange.hits as f64 * per_particle / time);
            let towards = if side == Side::High { 1.0 } else { -1.0 };
            pressure.push(towards * exchange.momentum[0] * per_particle / time);
            // A wall at rest at the temperature of the gas is given no
            // momentum along itself and no heat, but for the noise.
            assert!(exchange.momentum[1].abs() * per_particle / time < 0.02);
            assert!(exchange.energy.abs() * per_particle / time < 0.03);
        }
        temperature.push(mean_over(&profile, 0, 10, |cell| profile.temperature(cell)));
        density_at_a_wall.push(profile.number_density(0));
        density_at_a_wall.push(profile.number_density(9));
        // No particle is lost, and none leaves the domain.
        assert_eq!(planes.positions().len(), particles);
        assert!(
            planes
                .positions()
                .iter()
                .all(|x| (0.0..=length).contains(x))
        );
    }
    // The molecules that hit a unit of area in a unit of time: n √(T/2π).
    assert_measured(&hits, (1.0 / (2.0 * PI)).sqrt(), 2e-3);
    // The pressure, n T.
    assert_measured(&pressure, 1.0, 3e-3);
    assert_measured(&temperature, 1.0, 2e-3);
    // A wall that sent the particles back with the velocities of the gas,
    // and not with those of the gas that crosses a plane, would pile the
    // slow ones up before it.
    assert_measured(&density_at_a_wall, 1.0, 3e-3);
}

/// Fills a domain with the steady gas of free molecules between two walls:
/// those that go up come from the low wall, and those that go down from the
/// high one, each with the temperature and the velocity of its wall.
fn free_molecules<M: Default + Clone>(
    planes: &mut Planes<M>,
    particles: usize,
    low: DiffuseWall,
    high: DiffuseWall,
    rng: &mut Rng,
) {
    // The two walls send out as many: n₁ √T₁ = n₂ √T₂.
    let from_the_low_wall =
        high.temperature.sqrt() / (low.temperature.sqrt() + high.temperature.sqrt());
    for _ in 0..particles {
        let (wall, towards) = if rng.uniform() < from_the_low_wall {
            (low, 1.0)
        } else {
            (high, -1.0)
        };
        let width = wall.temperature.sqrt();
        let velocity = [
            towards * width * rng.normal().abs(),
            wall.velocity[0] + width * rng.normal(),
            wall.velocity[1] + width * rng.normal(),
        ];
        planes.add(planes.length() * rng.uniform(), velocity);
    }
}

#[test]
fn free_molecules_between_sliding_walls_carry_the_shear_stress_of_the_theory() {
    let (length, particles, time, steps) = (1.0, 40_000, 20.0, 400);
    let low = DiffuseWall::sliding(1.0, 0.3);
    let high = DiffuseWall::sliding(1.0, -0.2);
    let ends = Ends::Walls(Wall::Diffuse(low), Wall::Diffuse(high));
    // P_xy = n √(T/2π) (u_low - u_high).
    let stress = (1.0 / (2.0 * PI)).sqrt() * 0.5;

    let (mut by_the_faces, mut by_the_walls, mut by_the_gas, mut velocity) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for seed in 0..8 {
        let mut rng = Rng::new(200 + seed);
        let per_particle = length / particles as f64;
        let mut planes: Planes<Carry> = Planes::new(length, 8, ends, per_particle);
        free_molecules(&mut planes, particles, low, high, &mut rng);
        let mut profile = planes.profile();
        for _ in 0..steps {
            planes.drift(time / steps as f64, &mut rng);
            planes.sample(&mut profile);
        }
        by_the_faces.push(
            (1..8)
                .map(|face| planes.crossed(face).momentum[1])
                .sum::<f64>()
                / 7.0
                * per_particle
                / time,
        );
        by_the_walls.push(
            0.5 * (planes.exchange(Side::High).momentum[1]
                - planes.exchange(Side::Low).momentum[1])
                * per_particle
                / time,
        );
        by_the_gas.push(mean_over(&profile, 0, 8, |cell| profile.shear_stress(cell)));
        velocity.push(mean_over(&profile, 0, 8, |cell| profile.velocity(cell)[1]));
    }
    assert_measured(&by_the_faces, stress, 2e-3);
    assert_measured(&by_the_walls, stress, 2e-3);
    assert_measured(&by_the_gas, stress, 2e-3);
    // The gas moves at the mean of the two walls.
    assert_measured(&velocity, 0.05, 2e-3);
}

#[test]
fn free_molecules_between_a_hot_and_a_cold_wall_carry_the_heat_of_the_theory() {
    let (length, particles, time, steps) = (1.0, 40_000, 20.0, 400);
    let (hot, cold) = (1.44_f64, 0.64_f64);
    let low = DiffuseWall::at_rest(hot);
    let high = DiffuseWall::at_rest(cold);
    let ends = Ends::Walls(Wall::Diffuse(low), Wall::Diffuse(high));
    // Each wall sends out n √(T₁T₂) / (√T₁ + √T₂) × √(2/π) molecules, each
    // with the energy 2T of its wall on average.
    let sent = (hot * cold).sqrt() / (hot.sqrt() + cold.sqrt()) * (2.0 / PI).sqrt();
    let heat = sent * 2.0 * (hot - cold);

    let (mut by_the_faces, mut by_the_walls, mut by_the_gas, mut temperature, mut pressure) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for seed in 0..8 {
        let mut rng = Rng::new(300 + seed);
        let per_particle = length / particles as f64;
        let mut planes: Planes<Carry> = Planes::new(length, 8, ends, per_particle);
        free_molecules(&mut planes, particles, low, high, &mut rng);
        let mut profile = planes.profile();
        for _ in 0..steps {
            planes.drift(time / steps as f64, &mut rng);
            planes.sample(&mut profile);
        }
        by_the_faces.push(
            (1..8).map(|face| planes.crossed(face).energy).sum::<f64>() / 7.0 * per_particle / time,
        );
        by_the_walls.push(
            0.5 * (planes.exchange(Side::High).energy - planes.exchange(Side::Low).energy)
                * per_particle
                / time,
        );
        by_the_gas.push(mean_over(&profile, 0, 8, |cell| profile.heat_flux(cell)));
        temperature.push(mean_over(&profile, 0, 8, |cell| profile.temperature(cell)));
        pressure.push(planes.exchange(Side::High).momentum[0] * per_particle / time);
        // As many molecules go up as come down.
        let net = (1..8)
            .map(|face| planes.crossed(face).particles)
            .sum::<f64>()
            / 7.0;
        assert!(net.abs() * per_particle / time < 5e-3);
    }
    assert_measured(&by_the_faces, heat, 5e-3);
    assert_measured(&by_the_walls, heat, 5e-3);
    assert_measured(&by_the_gas, heat, 5e-3);
    // The temperature of the gas is the geometric mean of the two walls,
    // and so is its pressure over its density.
    assert_measured(&temperature, (hot * cold).sqrt(), 3e-3);
    assert_measured(&pressure, (hot * cold).sqrt(), 4e-3);
}

#[test]
fn a_wall_sends_out_the_share_of_its_beam() {
    let mut rng = Rng::new(4);
    let beam = Beam {
        share: 0.25,
        speed: 4.0,
        spread: 1e-6,
    };
    let source = DiffuseWall {
        temperature: 1.0,
        velocity: [0.0, 0.0],
        beam: Some(beam),
    };
    let ends = Ends::Walls(
        Wall::Diffuse(source),
        Wall::Diffuse(DiffuseWall::at_rest(1.0)),
    );
    let particles = 20_000;
    let mut planes: Planes<Carry> = gas_between(100.0, 10, ends, particles, &mut rng);
    // So short a time that nothing sent out by a wall reaches the other.
    planes.drift(1.0, &mut rng);

    let low = planes.exchange(Side::Low);
    assert!(low.hits > 60);
    let (share, error) = (
        low.beams as f64 / low.hits as f64,
        (0.25 * 0.75 / low.hits as f64).sqrt(),
    );
    assert!((share - 0.25).abs() < 4.0 * error, "{share} ± {error}");
    assert_eq!(planes.exchange(Side::High).beams, 0);

    // The particles of the beam have its speed into the gas exactly, and
    // no two of them the same velocity.
    let of_the_beam: Vec<Vector> = planes
        .velocities()
        .iter()
        .copied()
        .filter(|velocity| velocity[0] == 4.0)
        .collect();
    assert_eq!(of_the_beam.len() as u64, low.beams);
    for velocity in &of_the_beam {
        assert!(velocity[1].abs() < 1e-5 && velocity[2].abs() < 1e-5);
    }
    for pair in of_the_beam.windows(2) {
        assert_ne!(pair[0], pair[1]);
    }
    // And they are where a flight from the wall leaves them: within one
    // step of it.
    for (position, velocity) in planes.positions().iter().zip(planes.velocities()) {
        if velocity[0] == 4.0 {
            assert!(*position <= 4.0);
        }
    }
}

#[test]
fn collisions_between_periodic_ends_keep_the_momentum_and_the_energy() {
    let mut rng = Rng::new(5);
    let mut planes: Planes<Carry> = gas_between(20.0, 40, Ends::Periodic, 4_000, &mut rng);
    let (momentum, energy) = momentum_and_energy(&planes);
    let gas = HardSpheres::new(1.0);
    let mut step = HDsmc::of_order(2);
    for _ in 0..200 {
        planes
            .advance(&mut step, &gas, 0.02, Splitting::Strang, &mut rng)
            .unwrap();
    }
    assert_close(planes.time(), 4.0, 1e-9);
    assert!(planes.tally().collisions > 1000);
    assert_eq!(planes.tally().steps, 200 * 40);
    let (momentum_after, energy_after) = momentum_and_energy(&planes);
    for axis in 0..3 {
        assert_close(momentum_after[axis], momentum[axis], 1e-9);
    }
    assert_close(energy_after, energy, 1e-8);
}

#[test]
fn a_gas_in_equilibrium_is_left_so_by_the_collisions_of_its_cells() {
    // With collisions, between walls of each kind, with each of the number
    // densities, by both splittings: the gas stays at rest, even, and at
    // the temperature of the walls.
    let cases = [
        (WALLS_AT_REST, Density::OfTheStep, Splitting::InTurn),
        (WALLS_AT_REST, Density::LessOne, Splitting::Strang),
        (
            MIRRORS,
            Density::Averaged { steps: 50.0 },
            Splitting::InTurn,
        ),
        (Ends::Periodic, Density::LessOne, Splitting::Strang),
    ];
    let gas = MaxwellMolecules::new(1.0);
    for (case, (ends, density, splitting)) in cases.into_iter().enumerate() {
        let (mut ends_of_the_gas, mut middle, mut temperature, mut stress, mut heat) =
            (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for seed in 0..6 {
            let mut rng = Rng::new(400 + 10 * case as u64 + seed);
            let mut planes: Planes<Carry> = gas_between(10.0, 20, ends, 4_000, &mut rng);
            planes = planes.with_density(density);
            let mut step = HDsmc::of_order(2);
            let mut profile = planes.profile();
            for _ in 0..600 {
                planes
                    .advance(&mut step, &gas, 0.2, splitting, &mut rng)
                    .unwrap();
                planes.sample(&mut profile);
            }
            ends_of_the_gas.push(0.5 * (profile.number_density(0) + profile.number_density(19)));
            middle.push(mean_over(&profile, 5, 15, |cell| {
                profile.number_density(cell)
            }));
            temperature.push(mean_over(&profile, 0, 20, |cell| profile.temperature(cell)));
            stress.push(mean_over(&profile, 0, 20, |cell| {
                profile.shear_stress(cell)
            }));
            heat.push(mean_over(&profile, 0, 20, |cell| profile.heat_flux(cell)));
            assert!(planes.tally().check().is_ok(), "{:?}", planes.tally());
        }
        assert_measured(&ends_of_the_gas, 1.0, 6e-3);
        assert_measured(&middle, 1.0, 3e-3);
        assert_measured(&temperature, 1.0, 8e-3);
        assert_measured(&stress, 0.0, 2e-3);
        assert_measured(&heat, 0.0, 4e-3);
    }
}

/// The pairs that the steps of a domain selected, over the pairs of a gas
/// of the same number density in one large cell: `N ζ / 2` a step.
fn pairs_over_those_of_one_cell(density: Density, in_a_cell: usize, seed: u64) -> f64 {
    let cells = 50;
    let (width, time_step, steps) = (0.5, 0.1, 400);
    let particles = cells * in_a_cell;
    let mut rng = Rng::new(seed);
    let mut planes: Planes<Carry> = gas_between(
        cells as f64 * width,
        cells,
        Ends::Periodic,
        particles,
        &mut rng,
    );
    planes = planes.with_density(density);
    let gas = MaxwellMolecules::new(1.0);
    let mut step = HDsmc::of_order(2);
    // The mean of the particles of a cell is left to settle first.
    for _ in 0..100 {
        planes
            .advance(&mut step, &gas, time_step, Splitting::InTurn, &mut rng)
            .unwrap();
    }
    planes.clear_counts();
    for _ in 0..steps {
        planes
            .advance(&mut step, &gas, time_step, Splitting::InTurn, &mut rng)
            .unwrap();
    }
    let asked = planes.tally().collisions + planes.tally().collisions_not_made;
    asked as f64 / (0.5 * particles as f64 * time_step * steps as f64)
}

#[test]
fn the_pairs_of_cells_whose_particles_come_and_go() {
    let in_a_cell = 10;
    let runs = 12;
    let of = |density: Density, first_seed: u64| -> Vec<f64> {
        (0..runs)
            .map(|run| pairs_over_those_of_one_cell(density, in_a_cell, first_seed + run))
            .collect()
    };
    // With the particles that a cell holds at the step, the pairs go as
    // N², whose mean is above the square of the mean by the scatter of N:
    // by 1/N of it, less the little that 50 cells of a fixed total take
    // off.
    let of_the_step = of(Density::OfTheStep, 500);
    assert_measured(
        &of_the_step,
        1.0 + (1.0 - 1.0 / 50.0) / in_a_cell as f64,
        2e-3,
    );
    // With one particle fewer, they go as N (N - 1), which has the mean
    // N̄² (1 - 1/500), 500 being all the particles.
    let less_one = of(Density::LessOne, 600);
    assert_measured(&less_one, 1.0 - 1.0 / 500.0, 2e-3);
    // With a mean over many steps, the pairs are too many only by as much
    // as a cell keeps its particles from one step to the next.
    let averaged = of(Density::Averaged { steps: 200.0 }, 700);
    let (mean, error) = mean_and_error(&averaged);
    assert!(error < 2e-3);
    assert!(mean > 1.0 - 4.0 * error && mean < 1.02, "{mean} ± {error}");
}

#[test]
fn a_cell_that_is_refused_is_named() {
    let mut rng = Rng::new(6);
    let mut planes: Planes<Carry> = gas_between(4.0, 4, MIRRORS, 400, &mut rng);
    let gas = MaxwellMolecules::new(1.0);
    // The second order takes ζ = 2/3 at most, and this step asks for 1.
    let mut step = HDsmc::of_order(2);
    let refused = planes.collide(&mut step, &gas, 1.0, &mut rng).unwrap_err();
    assert_eq!(refused.cell, 0);
    assert!(matches!(refused.why, StepError::StepTooLong { .. }));
    assert!(refused.to_string().contains("cell 0"));
}

#[test]
fn empty_cells_and_cells_of_one_particle_are_stepped_over() {
    let mut rng = Rng::new(7);
    // A particle stands for so few molecules that the cell of three can
    // take the step.
    let mut planes: Planes<Carry> = Planes::new(10.0, 100, MIRRORS, 0.01);
    planes.fill(30, |_| ([0.0; 3], 1.0), &mut rng);
    for (name, density) in [
        ("of the step", Density::OfTheStep),
        ("less one", Density::LessOne),
        ("averaged", Density::Averaged { steps: 10.0 }),
    ] {
        let mut planes = planes.clone().with_density(density);
        let mut step = HDsmc::of_order(3);
        for gas in [
            &HardSpheres::new(1.0) as &dyn GasModel,
            &MaxwellMolecules::new(1.0),
        ] {
            for _ in 0..50 {
                planes
                    .advance(&mut step, gas, 0.05, Splitting::InTurn, &mut rng)
                    .unwrap_or_else(|refused| panic!("{name}: {refused}"));
            }
        }
        assert_eq!(planes.positions().len(), 30);
        assert!(planes.velocities().iter().flatten().all(|v| v.is_finite()));
    }
}

/// A collision step that writes down, for each number of particles that a
/// cell came with, how many cells there were, the collisions they were
/// due (`N ζ / 2` with the collision fraction of the cell) and how far
/// the collisions made were from that.
struct Watched<S> {
    step: S,
    /// By the particles of the cell: the cells, the collisions due, and
    /// the sum and the sum of squares of made less due.
    by_particles: Vec<(usize, f64, f64, f64)>,
}

impl<S: CollisionStep> CollisionStep for Watched<S> {
    type Memory = S::Memory;

    fn collide<G: GasModel + ?Sized>(
        &mut self,
        cell: Cell<'_>,
        memory: &mut S::Memory,
        time_step: f64,
        gas: &G,
        rng: &mut Rng,
    ) -> Result<Report, StepError> {
        let particles = cell.velocities.len();
        let report = self.step.collide(cell, memory, time_step, gas, rng)?;
        if self.by_particles.len() <= particles {
            self.by_particles.resize(particles + 1, (0, 0.0, 0.0, 0.0));
        }
        let due = 0.5 * particles as f64 * report.collision_fraction;
        let off = report.collisions as f64 - due;
        let of = &mut self.by_particles[particles];
        of.0 += 1;
        of.1 += due;
        of.2 += off;
        of.3 += off * off;
        Ok(report)
    }
}

/// How far the collisions of the cells of each size are from what they
/// were due, as a share of it, with its error: over the sizes that came
/// up `often` and more.
fn off_by_the_size_of_the_cell(
    order: usize,
    in_a_cell: usize,
    time_step: f64,
    steps: usize,
    often: usize,
    seed: u64,
) -> Vec<(usize, f64, f64)> {
    let cells = 40;
    let mut rng = Rng::new(seed);
    let mut planes: Planes<Carry> = gas_between(
        cells as f64 * 0.5,
        cells,
        Ends::Periodic,
        cells * in_a_cell,
        &mut rng,
    );
    planes = planes.with_density(Density::LessOne);
    let gas = MaxwellMolecules::new(1.0);
    let mut step = Watched {
        step: HDsmc::of_order(order),
        by_particles: Vec::new(),
    };
    for _ in 0..steps {
        planes
            .advance(&mut step, &gas, time_step, Splitting::InTurn, &mut rng)
            .unwrap();
    }
    // The run passes as a run of cells large enough for the order.
    assert!(planes.tally().check().is_ok());
    step.by_particles
        .iter()
        .enumerate()
        .filter(|(_, of)| of.0 >= often)
        .map(|(particles, &(times, due, off, squares))| {
            let times = times as f64;
            let spread = (squares / times - (off / times) * (off / times)).sqrt();
            (particles, off / due, spread * times.sqrt() / due)
        })
        .collect()
}

#[test]
fn a_cell_makes_the_collisions_it_is_due_whatever_its_number_of_particles() {
    // What a cell carries from step to step is not random, and a cell
    // whose number of particles went through the same few values could
    // come to round the same way at every step of a kind. In a flow the
    // particles of a cell come and go at random, and no size of cell is
    // left short or given too much: the cells are sorted by their
    // particles, and the collisions they made set against those due.
    // More steps can be asked for, to look closer.
    let steps = std::env::var("HDSMC_STEPS_IN_STEP")
        .ok()
        .and_then(|steps| steps.parse().ok())
        .unwrap_or(30_000);
    for (order, in_a_cell, time_step) in [(2, 20, 0.2), (3, 20, 0.15), (2, 100, 0.4), (3, 100, 0.3)]
    {
        let by_size =
            off_by_the_size_of_the_cell(order, in_a_cell, time_step, steps, steps / 3, 31);
        assert!(by_size.len() >= 12, "{}", by_size.len());
        let mut worst: f64 = 0.0;
        let mut squares = 0.0;
        for &(particles, off, error) in &by_size {
            println!("order {order}, {particles:4} particles: {off:+.5} ± {error:.5}");
            worst = worst.max((off / error).abs());
            squares += (off / error) * (off / error);
        }
        let scatter = (squares / by_size.len() as f64).sqrt();
        println!(
            "order {order}, {in_a_cell} a cell: {} sizes, rms {scatter:.2}, worst {worst:.2}",
            by_size.len()
        );
        assert!(
            worst < 4.5 && scatter < 1.5,
            "order {order}: {worst}, {scatter}"
        );
    }
}
