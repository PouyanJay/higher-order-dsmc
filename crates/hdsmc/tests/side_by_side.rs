//! The checks on the collisions of a round made side by side, Section 8 of
//! the build plan: the step gives the same gas on any number of
//! processors, no particle is in two pairs of a round, every pair is as
//! likely as any other, and the gas follows the collision equation to the
//! order of the method as it does with the collisions made one by one.

mod common;

use std::collections::HashSet;

use common::{
    anisotropy, assert_close, assert_measured, assert_ruled_out, energy, gas_at_rest,
    mean_and_error, momentum, series_of_the_exponential,
};
use hdsmc::gas::{HardSpheres, MaxwellMolecules, Mixture};
use hdsmc::probabilities::{Probabilities, Series};
use hdsmc::random::Rng;
use hdsmc::side_by_side::Pieces;
use hdsmc::step::{Cell, CollisionStep, Report};
use hdsmc::vector::Vector;
use hdsmc::{Carry, HDsmc, SideBySide};

/// Pieces so small that a cell of some thousand particles is cut into
/// many blocks, boxes and runs.
const SMALL_PIECES: Pieces = Pieces {
    block: 700,
    in_a_box: 150,
    run: 90,
    spare: 6.0,
};

/// `C(2j, j) / 4^j`, the anisotropy of the group `f_j` as a share of that
/// of `f_0`, Eq. (31).
fn anisotropy_of_group(j: usize) -> f64 {
    (1..=j)
        .map(|i| (2 * i - 1) as f64 / (2 * i) as f64)
        .product()
}

/// The share of the anisotropy that one step of the method of order `m`
/// leaves, by the shares of its groups, Eq. (32).
fn anisotropy_left(order: usize, zeta: f64) -> f64 {
    Series::new(order)
        .shares(zeta)
        .iter()
        .enumerate()
        .map(|(j, share)| share * anisotropy_of_group(j))
        .sum()
}

/// Takes steps of a cell of Maxwell molecules whose number density is one.
fn take_steps(
    step: &mut SideBySide<Series>,
    velocities: &mut [Vector],
    memory: &mut Carry,
    zeta: f64,
    steps: usize,
    rng: &mut Rng,
) -> Vec<Report> {
    let gas = MaxwellMolecules::new(1.0);
    let volume = velocities.len() as f64;
    (0..steps)
        .map(|_| {
            step.collide(Cell::new(velocities, volume, 1.0), memory, zeta, &gas, rng)
                .unwrap()
        })
        .collect()
}

#[test]
fn a_seed_gives_the_same_gas_on_any_number_of_processors() {
    for (order, zeta, particles, pieces) in [
        (1, 0.4, 20_000, SMALL_PIECES),
        (2, 0.3, 20_000, SMALL_PIECES),
        (2, 2.0 / 3.0, 50_000, SMALL_PIECES),
        (3, 0.5, 30_000, SMALL_PIECES),
        (4, 0.35, 30_000, SMALL_PIECES),
        (5, 0.3, 40_000, SMALL_PIECES),
        (2, 0.3, 300_000, Pieces::USUAL),
        (3, 0.3, 300_000, Pieces::USUAL),
    ] {
        let mut start = Rng::new(order as u64);
        let gas = gas_at_rest(particles, [2.2, 0.4, 0.4], &mut start);
        let run = |processors: usize| {
            let mut step = SideBySide::of_order(order)
                .on(processors)
                .in_pieces(pieces)
                .checked();
            let mut velocities = gas.clone();
            let mut memory = Carry::default();
            let mut rng = Rng::new(77);
            let reports = take_steps(&mut step, &mut velocities, &mut memory, zeta, 4, &mut rng);
            assert!(step.was_side_by_side());
            (velocities, memory, reports, step.groups(), rng.next_u64())
        };
        let on_one = run(1);
        for processors in [2, 3, 7] {
            assert!(
                run(processors) == on_one,
                "order {order} on {processors} processors is not what it is on one"
            );
        }
        // And the collisions were made: the gas is not as it began.
        assert!(on_one.0 != gas);
        assert!(on_one.2.iter().all(|report| report.collisions > 0));
    }
}

#[test]
fn a_small_cell_and_a_mixture_are_left_to_the_step_that_goes_one_by_one() {
    let gas = MaxwellMolecules::new(1.0);
    let mut start = Rng::new(3);
    let cell = gas_at_rest(
        SideBySide::<Series>::SMALLEST_CELL - 1,
        [2.2, 0.4, 0.4],
        &mut start,
    );
    let volume = cell.len() as f64;

    let mut side_by_side = SideBySide::of_order(3).on(4);
    let mut one_by_one = HDsmc::of_order(3);
    let (mut a, mut b) = (cell.clone(), cell.clone());
    let (mut kept_a, mut kept_b) = (Carry::default(), Carry::default());
    let (mut rng_a, mut rng_b) = (Rng::new(5), Rng::new(5));
    for _ in 0..3 {
        let of_a = side_by_side
            .collide(
                Cell::new(&mut a, volume, 1.0),
                &mut kept_a,
                0.4,
                &gas,
                &mut rng_a,
            )
            .unwrap();
        let of_b = one_by_one
            .collide(
                Cell::new(&mut b, volume, 1.0),
                &mut kept_b,
                0.4,
                &gas,
                &mut rng_b,
            )
            .unwrap();
        assert!(!side_by_side.was_side_by_side());
        assert_eq!(of_a, of_b);
        assert_eq!(side_by_side.groups(), one_by_one.groups());
        assert_eq!(
            side_by_side.collisions_per_round(),
            one_by_one.collisions_per_round()
        );
    }
    assert!(a == b && kept_a == kept_b);
    assert!(a != cell);

    // A mixture, in a cell large enough to be shared out were it one gas.
    let mixture = Mixture::of_two(
        [1.5, 0.5],
        [MaxwellMolecules::new(0.8), MaxwellMolecules::new(1.2)],
        MaxwellMolecules::new(1.0),
    );
    let cell = gas_at_rest(40_000, [1.0, 1.0, 1.0], &mut start);
    let names: Vec<u8> = (0..cell.len())
        .map(|particle| (particle % 3 == 0) as u8)
        .collect();
    let volume = cell.len() as f64;
    let (mut a, mut b) = (cell.clone(), cell.clone());
    let (mut kept_a, mut kept_b) = (Carry::default(), Carry::default());
    let of_a = side_by_side
        .collide(
            Cell::new(&mut a, volume, 1.0).of_gases(&names),
            &mut kept_a,
            0.3,
            &mixture,
            &mut rng_a,
        )
        .unwrap();
    let of_b = one_by_one
        .collide(
            Cell::new(&mut b, volume, 1.0).of_gases(&names),
            &mut kept_b,
            0.3,
            &mixture,
            &mut rng_b,
        )
        .unwrap();
    assert!(!side_by_side.was_side_by_side());
    assert_eq!(of_a, of_b);
    assert!(a == b && a != cell);
}

#[test]
fn the_collisions_keep_the_momentum_and_the_energy_of_the_cell() {
    for order in 1..=4 {
        let mut rng = Rng::new(40 + order as u64);
        let mut velocities = gas_at_rest(60_000, [1.7, 0.9, 0.4], &mut rng);
        for velocity in &mut velocities {
            velocity[1] += 0.3;
        }
        let (momentum_before, energy_before) = (momentum(&velocities), energy(&velocities));
        let mut step = SideBySide::of_order(order).on(3).checked();
        let mut memory = Carry::default();
        take_steps(&mut step, &mut velocities, &mut memory, 0.3, 5, &mut rng);
        let after = momentum(&velocities);
        for axis in 0..3 {
            assert_close(after[axis], momentum_before[axis], 1e-8);
        }
        assert_close(energy(&velocities) / energy_before, 1.0, 1e-12);
    }
}

#[test]
fn every_group_is_left_with_its_share_and_no_particle_is_in_two_pairs_of_a_round() {
    for (order, zeta) in [(2, 0.3), (3, 0.5), (4, 0.4), (5, 0.33)] {
        let particles = 80_000;
        let mut rng = Rng::new(order as u64);
        let mut velocities = gas_at_rest(particles, [2.2, 0.4, 0.4], &mut rng);
        let mut step = SideBySide::of_order(order)
            .on(4)
            .in_pieces(SMALL_PIECES)
            .checked();
        let mut memory = Carry::default();
        let shares = step.probabilities().shares(zeta);
        let mut in_group = vec![0.0; order + 1];
        let steps = 20;
        for _ in 0..steps {
            let reports = take_steps(&mut step, &mut velocities, &mut memory, zeta, 1, &mut rng);
            let report = &reports[0];
            assert_eq!(report.kin_paired, 0);
            assert_eq!(report.collisions_not_made, 0);
            assert_eq!(report.owed_let_go, 0.0);
            assert_eq!(
                report.collisions,
                step.collisions_per_round().iter().sum::<usize>()
            );

            let groups = step.groups();
            assert_eq!(groups.len(), particles);
            for &group in &groups {
                in_group[usize::from(group)] += 1.0;
            }

            // The group of a particle is the last round that paired it,
            // and the two particles of a pair of round k were, until
            // then, of two groups whose numbers add up to k - 1.
            let mut group_now = vec![0_usize; particles];
            for round in 1..=order {
                let pairs = step.pairs_of_round(round);
                assert_eq!(pairs.len(), step.collisions_per_round()[round - 1]);
                let mut seen = HashSet::new();
                for &(first, second) in &pairs {
                    assert!(seen.insert(first) && seen.insert(second));
                    assert_eq!(group_now[first] + group_now[second], round - 1);
                }
                for &(first, second) in &pairs {
                    group_now[first] = round;
                    group_now[second] = round;
                }
            }
            let last: Vec<u16> = group_now.iter().map(|&group| group as u16).collect();
            assert_eq!(last, groups);
        }
        // Over the steps a group holds its share, to within what a cell
        // carries from step to step.
        for (group, &share) in shares.iter().enumerate() {
            let due = steps as f64 * particles as f64 * share;
            assert!(
                (in_group[group] - due).abs() <= 10.0,
                "order {order}, group {group}: {} particles, {due} due",
                in_group[group]
            );
        }
    }
}

#[test]
fn no_two_particles_that_have_met_are_paired_but_those_that_the_step_counts() {
    // In a cell of few particles the partners that have met are many, and
    // the pairs of every round are looked at one by one: each particle
    // with every particle that its velocity depends on. These cells are
    // far smaller than the step shares out unless told to, and now and
    // then a pair of kin is the only pair of its kind in its round, with
    // no other to change partners with: the step counts it.
    let mut paired_kin = 0;
    let mut steps_with_kin_to_part = 0;
    for (order, zeta, particles) in [
        (3, 0.5, 300),
        (4, 0.4, 400),
        (5, 0.33, 2000),
        (6, 0.28, 3000),
    ] {
        let mut rng = Rng::new(90 + order as u64);
        let mut velocities = gas_at_rest(particles, [2.2, 0.4, 0.4], &mut rng);
        let mut step = SideBySide::of_order(order)
            .on(3)
            .from_cells_of(100)
            .in_pieces(Pieces {
                block: 64,
                in_a_box: 16,
                run: 8,
                spare: 6.0,
            })
            .checked();
        let mut memory = Carry::default();
        for _ in 0..200 {
            let reports = take_steps(&mut step, &mut velocities, &mut memory, zeta, 1, &mut rng);
            assert!(step.was_side_by_side());
            let mut families: Vec<HashSet<usize>> = (0..particles)
                .map(|particle| HashSet::from([particle]))
                .collect();
            let mut kin = 0;
            for round in 1..=order {
                for (first, second) in step.pairs_of_round(round) {
                    kin += usize::from(!families[first].is_disjoint(&families[second]));
                    let both: HashSet<usize> =
                        families[first].union(&families[second]).copied().collect();
                    families[first] = both.clone();
                    families[second] = both;
                }
            }
            // The step counts the pairs of kin that it could not part, and
            // there are no others.
            assert_eq!(kin, reports[0].kin_paired);
            paired_kin += kin;
            steps_with_kin_to_part += 1;
        }
    }
    eprintln!("{paired_kin} pairs of kin in {steps_with_kin_to_part} steps");
    assert!(paired_kin <= 40);
}

/// How often each two particles of a small cell are paired in a round, over
/// many steps of many cells: `counts[first][second]` for `first < second`.
fn how_often_each_two_are_paired(
    order: usize,
    round: usize,
    zeta: f64,
    particles: usize,
    pieces: Pieces,
    steps: usize,
) -> (Vec<Vec<u32>>, usize) {
    let mut rng = Rng::new(order as u64 * 1000 + particles as u64);
    let mut velocities = gas_at_rest(particles, [1.0, 1.0, 1.0], &mut rng);
    let mut step = SideBySide::of_order(order)
        .on(2)
        .from_cells_of(2)
        .in_pieces(pieces)
        .checked();
    let mut memory = Carry::default();
    let mut counts = vec![vec![0_u32; particles]; particles];
    let mut pairs = 0;
    for _ in 0..steps {
        take_steps(&mut step, &mut velocities, &mut memory, zeta, 1, &mut rng);
        assert!(step.was_side_by_side());
        for (first, second) in step.pairs_of_round(round) {
            counts[first.min(second)][first.max(second)] += 1;
            pairs += 1;
        }
    }
    (counts, pairs)
}

/// Checks that every two particles were paired as often as any other two,
/// to within five spreads of the count, and by the sum of the squares of
/// what each count is off.
#[track_caller]
fn assert_every_two_as_often(counts: &[Vec<u32>], pairs: usize) {
    let particles = counts.len();
    let twos = (particles * (particles - 1) / 2) as f64;
    let due = pairs as f64 / twos;
    let spread = (due * (1.0 - 1.0 / twos)).sqrt();
    let mut chi_square = 0.0;
    for (first, row) in counts.iter().enumerate() {
        for (second, &count) in row.iter().enumerate().skip(first + 1) {
            let off = f64::from(count) - due;
            assert!(
                off.abs() <= 5.0 * spread,
                "{first} and {second} were paired {count} times, and {due:.0} are due"
            );
            chi_square += off * off / due;
        }
    }
    // The sum is about the number of twos, with a spread of the root of
    // twice that.
    assert!(
        (chi_square - twos).abs() <= 5.0 * (2.0 * twos).sqrt(),
        "the counts are off by {chi_square:.0} in all, and {twos} is due"
    );
}

#[test]
fn every_two_particles_are_as_likely_to_be_paired_as_any_other_two() {
    // A cell of 24 particles, cut into many blocks, boxes and runs: in
    // the one round of the first order, and in the first round of the
    // second and the third.
    let tiny = Pieces {
        block: 5,
        in_a_box: 3,
        run: 2,
        spare: 6.0,
    };
    for (order, zeta) in [(1, 0.5), (2, 0.4), (3, 0.3)] {
        let (counts, pairs) = how_often_each_two_are_paired(order, 1, zeta, 24, tiny, 150_000);
        assert!(pairs > 300_000);
        assert_every_two_as_often(&counts, pairs);
    }
    // One block and one box, as a cell of this size is with the usual
    // pieces.
    let (counts, pairs) = how_often_each_two_are_paired(1, 1, 0.5, 24, Pieces::USUAL, 150_000);
    assert_every_two_as_often(&counts, pairs);
}

#[test]
fn every_two_are_as_likely_where_too_few_are_picked_and_it_is_done_again() {
    // A cell of 600 particles of which a quarter collide, with next to
    // nothing picked to spare: the picked are too few at some steps in
    // every hundred, and are picked again. Looked at: the first 30
    // particles of the cell.
    let bare = Pieces {
        block: 64,
        in_a_box: 16,
        run: 8,
        spare: 0.0,
    };
    let particles = 600;
    let (counts, _) = how_often_each_two_are_paired(1, 1, 0.25, particles, bare, 400_000);
    let some: Vec<Vec<u32>> = counts[..30].iter().map(|row| row[..30].to_vec()).collect();
    let pairs_of_these: u32 = some.iter().flatten().sum();
    // Of all the twos of the cell, the share that are of these 30.
    let share = (30.0 * 29.0) / (particles as f64 * (particles as f64 - 1.0));
    let all: usize = 400_000 * (particles as f64 * 0.25 / 2.0) as usize;
    assert_close(f64::from(pairs_of_these) / all as f64 / share, 1.0, 0.02);
    assert_every_two_as_often(&some, pairs_of_these as usize);
}

#[test]
fn one_step_leaves_the_anisotropy_that_its_order_predicts() {
    let cases: [(usize, f64, &[usize]); 7] = [
        (1, 0.3, &[2]),
        (2, 0.3, &[1]),
        (3, 0.3, &[1]),
        (4, 0.3, &[1]),
        (2, 0.5, &[1, 3]),
        (3, 0.5, &[1, 2]),
        (2, 2.0 / 3.0, &[1, 3]),
    ];
    for (order, zeta, others) in cases {
        let left: Vec<f64> = (0..24)
            .map(|run| {
                let mut rng = Rng::new(1000 * order as u64 + run);
                let mut velocities = gas_at_rest(400_000, [2.2, 0.4, 0.4], &mut rng);
                let before = anisotropy(&velocities);
                let mut step = SideBySide::of_order(order).on(4);
                let mut memory = Carry::default();
                take_steps(&mut step, &mut velocities, &mut memory, zeta, 1, &mut rng);
                anisotropy(&velocities) / before
            })
            .collect();
        let (mean, error) = mean_and_error(&left);
        eprintln!(
            "order {order}, ζ = {zeta:.3}: measured {mean:.6} ± {error:.6}, predicted {:.6}",
            anisotropy_left(order, zeta)
        );
        assert_measured(&left, anisotropy_left(order, zeta), 5e-4);
        for &other in others {
            assert_ruled_out(&left, series_of_the_exponential(-zeta / 2.0, other));
        }
    }
}

#[test]
fn eq_31_each_group_has_the_anisotropy_of_its_histories() {
    let order = 4;
    let zeta = 0.35;
    let mut seen: Vec<Vec<f64>> = vec![Vec::new(); order + 1];
    for run in 0..24 {
        let mut rng = Rng::new(2000 + run);
        let mut velocities = gas_at_rest(1_000_000, [2.2, 0.4, 0.4], &mut rng);
        let before = anisotropy(&velocities);
        let mut step = SideBySide::of_order(order).on(4);
        let mut memory = Carry::default();
        take_steps(&mut step, &mut velocities, &mut memory, zeta, 1, &mut rng);

        let groups = step.groups();
        for (group, seen) in seen.iter_mut().enumerate() {
            let members: Vec<Vector> = velocities
                .iter()
                .zip(&groups)
                .filter(|&(_, &of)| usize::from(of) == group)
                .map(|(&velocity, _)| velocity)
                .collect();
            let squares = |axis: usize| {
                members.iter().map(|v| v[axis] * v[axis]).sum::<f64>() / members.len() as f64
            };
            seen.push((squares(0) - 0.5 * (squares(1) + squares(2))) / before);
        }
    }
    for (group, seen) in seen.iter().enumerate() {
        let (mean, error) = mean_and_error(seen);
        eprintln!(
            "group {group}: anisotropy {mean:.5} ± {error:.5}, predicted {:.5}",
            anisotropy_of_group(group)
        );
        assert_measured(seen, anisotropy_of_group(group), 5e-3);
    }
}

#[test]
fn many_steps_relax_the_anisotropy_as_the_order_predicts() {
    for (order, zeta, steps) in [(2, 0.5, 6), (3, 0.5, 6), (2, 0.25, 12)] {
        let left: Vec<f64> = (0..16)
            .map(|run| {
                let mut rng = Rng::new(3000 + 10 * order as u64 + run);
                let mut velocities = gas_at_rest(400_000, [2.2, 0.4, 0.4], &mut rng);
                let before = anisotropy(&velocities);
                let mut step = SideBySide::of_order(order).on(4);
                let mut memory = Carry::default();
                take_steps(
                    &mut step,
                    &mut velocities,
                    &mut memory,
                    zeta,
                    steps,
                    &mut rng,
                );
                anisotropy(&velocities) / before
            })
            .collect();
        assert_measured(&left, anisotropy_left(order, zeta).powi(steps as i32), 1e-3);
    }
}

#[test]
fn a_gas_of_hard_spheres_in_equilibrium_stays_as_it_is() {
    // Hard spheres have an acceptance test, which draws from the random
    // numbers of its run of pairs.
    let gas = HardSpheres::new(1.0);
    for order in [2, 3] {
        let mut rng = Rng::new(50 + order as u64);
        let mut velocities = gas_at_rest(200_000, [1.0, 1.0, 1.0], &mut rng);
        let volume = velocities.len() as f64;
        let fourth_before = common::fourth_moment(&velocities);
        let mut step = SideBySide::of_order(order).on(4).checked();
        let mut memory = Carry::default();
        let mut dummies = 0;
        let mut collisions = 0;
        for _ in 0..30 {
            let report = step
                .collide(
                    Cell::new(&mut velocities, volume, 1.0),
                    &mut memory,
                    0.02,
                    &gas,
                    &mut rng,
                )
                .unwrap();
            dummies += report.dummy_collisions;
            collisions += report.collisions;
        }
        assert!(dummies > collisions / 2 && dummies < collisions);
        // The fourth moment of a Maxwellian is 15, and its scatter in
        // 200 000 particles is 0.07.
        assert_close(common::fourth_moment(&velocities), fourth_before, 0.4);
        assert_close(anisotropy(&velocities), 0.0, 0.02);
    }
}

/// The time of a step on one processor and on several: not a check, a
/// look. `cargo test --release -p hdsmc --test side_by_side -- --ignored
/// --nocapture`.
#[test]
#[ignore]
fn how_long_a_step_takes() {
    let particles = 4_000_000;
    let zeta = 0.3;
    let gas = MaxwellMolecules::new(1.0);
    let mut start = Rng::new(1);
    let cell = gas_at_rest(particles, [2.2, 0.4, 0.4], &mut start);
    let volume = particles as f64;
    let steps = 12;

    let time = |name: &str, step: &mut dyn FnMut(&mut [Vector], &mut Rng) -> Report| {
        let mut velocities = cell.clone();
        let mut rng = Rng::new(9);
        let mut times = Vec::new();
        let mut pairs = 0;
        for _ in 0..steps {
            let started = std::time::Instant::now();
            let report = step(&mut velocities, &mut rng);
            times.push(started.elapsed().as_secs_f64() * 1e3);
            pairs = report.collisions;
        }
        // The first steps make room for what the step keeps.
        let rest = &times[2..];
        let mean = rest.iter().sum::<f64>() / rest.len() as f64;
        let least = rest.iter().copied().fold(f64::INFINITY, f64::min);
        eprintln!(
            "{name:28} {mean:8.2} ms a step, {least:8.2} at the least, {:6.1} ns a pair",
            least * 1e6 / pairs as f64
        );
    };

    for order in [2, 3] {
        let mut step = HDsmc::of_order(order);
        let mut memory = Carry::default();
        time(
            &format!("order {order}, one by one"),
            &mut |velocities, rng| {
                step.collide(
                    Cell::new(velocities, volume, 1.0),
                    &mut memory,
                    zeta,
                    &gas,
                    rng,
                )
                .unwrap()
            },
        );
        for processors in [1, 2, 4, 6, 8, 10] {
            let mut step = SideBySide::of_order(order).on(processors);
            let mut memory = Carry::default();
            time(
                &format!("order {order}, on {processors}"),
                &mut |velocities, rng| {
                    step.collide(
                        Cell::new(velocities, volume, 1.0),
                        &mut memory,
                        zeta,
                        &gas,
                        rng,
                    )
                    .unwrap()
                },
            );
        }
    }
}
