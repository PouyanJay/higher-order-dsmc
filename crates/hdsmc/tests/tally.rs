//! The checks on the tally of a run: that it adds up what the steps report,
//! that it tells a run whose cells were large enough from one whose cells
//! were not, and that the fewest particles given for each order are the
//! ones that the step itself bears out.

use hdsmc::gas::MaxwellMolecules;
use hdsmc::probabilities::{Probabilities, Series};
use hdsmc::random::Rng;
use hdsmc::step::{Cell, CollisionStep, Report};
use hdsmc::tally::{
    MOST_COUNTED_IN_A_THOUSAND, TooFewParticles, check_particles, fewest_particles,
};
use hdsmc::vector::Vector;
use hdsmc::{Carry, HDsmc, Tally};

/// The tally of one cell of Maxwell molecules over many steps, at the given
/// part of the longest step of its order. The cell is kept from step to
/// step, or is a new cell at every step.
fn run(order: usize, part: f64, particles: usize, steps: usize, new_cell_each_step: bool) -> Tally {
    let gas = MaxwellMolecules::new(1.0);
    let zeta = part * Series::new(order).longest_step();
    let mut rng = Rng::new((31 * order + particles) as u64 + u64::from(new_cell_each_step));
    let mut velocities: Vec<Vector> = (0..particles)
        .map(|_| [rng.normal(), rng.normal(), rng.normal()])
        .collect();
    let mut step = HDsmc::of_order(order);
    let mut memory = Carry::default();
    let mut tally = Tally::new();
    for _ in 0..steps {
        if new_cell_each_step {
            memory = Carry::default();
        }
        // A cell of unit number density: the time step is the collision
        // fraction.
        let cell = Cell::new(&mut velocities, particles as f64, 1.0);
        let report = step
            .collide(cell, &mut memory, zeta, &gas, &mut rng)
            .unwrap();
        assert!((report.collision_fraction - zeta).abs() < 1e-12);
        tally.add(&report);
    }
    tally
}

#[test]
fn a_tally_adds_up_the_reports() {
    let first = Report {
        bound: 2.0,
        collision_fraction: 0.5,
        collisions: 10,
        dummy_collisions: 3,
        above_the_bound: 1,
        evened: 1,
        kin_paired: 2,
        collisions_not_made: 4,
        left_odd: 5,
        owed_let_go: 0.25,
        replaced: 6,
    };
    let second = Report {
        collisions: 7,
        dummy_collisions: 1,
        owed_let_go: 1.5,
        replaced: 2,
        ..Report::default()
    };

    let mut tally = Tally::new();
    assert_eq!(tally, Tally::default());
    tally.add(&first);
    tally.add(&second);
    let expected = Tally {
        steps: 2,
        collisions: 17,
        dummy_collisions: 4,
        above_the_bound: 1,
        evened: 1,
        kin_paired: 2,
        collisions_not_made: 4,
        left_odd: 5,
        owed_let_go: 1.75,
        replaced: 8,
    };
    assert_eq!(tally, expected);
    // The particles that a step replaced are part of what it did, and
    // not a sign of a cell too small.

    // What a cell too small is known by, all together, and as a share of
    // the collisions asked for: the 17 made and the 4 not made.
    assert_eq!(tally.counted(), 2.0 + 4.0 + 5.0 + 1.75);
    assert!((tally.counted_in_a_thousand() - 1000.0 * 12.75 / 21.0).abs() < 1e-9);

    // The tallies of two cells, or of two parts of a run, add up as their
    // reports would have.
    let mut other = Tally::new();
    other.add(&second);
    other.add(&first);
    other.add(&first);
    let mut both = tally.clone();
    both.add_tally(&other);
    let mut one_by_one = Tally::new();
    for report in [&first, &second, &second, &first, &first] {
        one_by_one.add(report);
    }
    assert_eq!(both, one_by_one);
    assert_eq!(both.steps, 5);
}

#[test]
fn a_tally_with_nothing_counted_passes() {
    // No step at all, and steps that made no collision.
    let mut tally = Tally::new();
    assert_eq!(tally.counted_in_a_thousand(), 0.0);
    assert_eq!(tally.check(), Ok(()));
    tally.add(&Report::default());
    assert_eq!(tally.counted_in_a_thousand(), 0.0);
    assert_eq!(tally.check(), Ok(()));
}

#[test]
fn the_most_that_passes_is_one_in_a_thousand() {
    assert_eq!(MOST_COUNTED_IN_A_THOUSAND, 1.0);

    let mut tally = Tally {
        steps: 100,
        collisions: 5000,
        kin_paired: 3,
        left_odd: 2,
        ..Tally::default()
    };
    // Five in five thousand: one in a thousand, which passes.
    assert_eq!(tally.counted_in_a_thousand(), 1.0);
    assert_eq!(tally.check(), Ok(()));

    // Each of the four things counts, and one more of any is too many.
    for add in 0..4 {
        let mut over = tally.clone();
        match add {
            0 => over.kin_paired += 1,
            1 => over.left_odd += 1,
            2 => over.collisions_not_made += 1,
            _ => over.owed_let_go += 1.0,
        }
        let too_small = over.check().unwrap_err();
        assert!(too_small.counted_in_a_thousand > 1.0);
        assert_eq!(too_small.tally, over);
    }

    // What the steps did as they are meant to is not counted.
    tally.evened += 1000;
    tally.dummy_collisions += 1000;
    tally.above_the_bound += 1000;
    assert_eq!(tally.check(), Ok(()));
}

#[test]
fn a_run_says_in_words_what_was_counted() {
    let tally = Tally {
        steps: 40,
        collisions: 90,
        kin_paired: 7,
        left_odd: 11,
        collisions_not_made: 10,
        owed_let_go: 2.5,
        ..Tally::default()
    };
    let said = tally.check().unwrap_err().to_string();
    assert!(said.contains("305.000 was counted in every thousand"));
    assert!(said.contains("40 steps of cells and 90 collisions"));
    assert!(said.contains("7 pairs of particles that had met"));
    assert!(said.contains("11 odd numbers left odd"));
    assert!(said.contains("10 collisions not made"));
    assert!(said.contains("2.5 particles owed and let go"));
}

#[test]
fn cells_of_too_few_particles_are_warned_of_before_the_run() {
    assert_eq!(
        [1, 2, 3, 4, 5, 6].map(fewest_particles),
        [2, 4, 8, 36, 275, 1500].map(Some)
    );
    // No number is given where none was measured.
    assert_eq!(fewest_particles(0), None);
    assert_eq!(fewest_particles(7), None);

    for order in 1..=6 {
        let fewest = fewest_particles(order).unwrap();
        assert_eq!(check_particles(order, fewest as f64), Ok(()));
        assert_eq!(check_particles(order, 1e6), Ok(()));
        let warning = check_particles(order, fewest as f64 - 0.5).unwrap_err();
        assert_eq!(
            warning,
            TooFewParticles {
                order,
                particles_of_a_cell: fewest as f64 - 0.5,
                fewest,
            }
        );
    }
    assert_eq!(check_particles(7, 2.0), Ok(()));

    let said = check_particles(4, 20.0).unwrap_err().to_string();
    assert!(said.contains("cells of 20 particles are few for order 4"));
    assert!(said.contains("room from 36 particles"));
}

#[test]
fn from_the_fewest_particles_of_its_order_a_cell_reports_nothing() {
    // At the longest step of each order, in a cell kept and in a new one,
    // a cell of the fewest particles has nothing counted over many steps.
    // A cell of clearly fewer has.
    for (order, steps, fewer) in [
        (2, 1_000_000, 3),
        (3, 1_000_000, 7),
        (4, 1_000_000, 30),
        (5, 300_000, 128),
        (6, 100_000, 700),
    ] {
        let fewest = fewest_particles(order).unwrap();
        for new_cell_each_step in [false, true] {
            let tally = run(order, 1.0, fewest, steps, new_cell_each_step);
            assert_eq!(
                tally.counted(),
                0.0,
                "order {order} in {fewest} particles: {tally:?}"
            );
            assert_eq!(tally.steps, steps as u64);
            assert!(tally.collisions > 0);

            let tally = run(order, 1.0, fewer, steps, new_cell_each_step);
            assert!(
                tally.counted() > 0.0,
                "order {order} in {fewer} particles: {tally:?}"
            );
        }
    }
}

#[test]
fn the_tally_tells_cells_large_enough_from_cells_too_small() {
    // What is counted in a thousand collisions, at the longest step of the
    // order, against the error of one step that was measured for the same
    // cell (the table at the head of `tally.rs`).
    let counted = |order, particles, steps| {
        let kept = run(order, 1.0, particles, steps, false);
        let new = run(order, 1.0, particles, steps, true);
        eprintln!(
            "order {order} in {particles} particles: {:.3} in a thousand in a cell kept, {:.3} \
             in a new one",
            kept.counted_in_a_thousand(),
            new.counted_in_a_thousand()
        );
        [kept, new]
    };

    // Large enough: nothing counted, or so little that the step is right
    // to all that was measured.
    for (order, particles, steps, most) in [
        (3, 20, 200_000, 0.0),
        (5, 100, 400_000, 0.2),
        (6, 300, 200_000, 0.05),
        (4, 30, 1_000_000, 1.0),
    ] {
        for tally in counted(order, particles, steps) {
            assert!(tally.counted_in_a_thousand() <= most);
            assert_eq!(tally.check(), Ok(()));
        }
    }

    // Too small: the step is out by more than a part in ten thousand, and
    // the tally says so.
    for (order, particles, steps, least) in [
        (4, 20, 1_000_000, 1.0),
        (3, 7, 1_000_000, 2.0),
        (4, 10, 1_000_000, 5.0),
        (4, 8, 1_000_000, 10.0),
        (2, 3, 1_000_000, 100.0),
        (2, 2, 1_000_000, 100.0),
    ] {
        for tally in counted(order, particles, steps) {
            assert!(tally.counted_in_a_thousand() > least);
            let too_small = tally.check().unwrap_err();
            assert_eq!(
                too_small.counted_in_a_thousand,
                tally.counted_in_a_thousand()
            );
        }
    }
}
