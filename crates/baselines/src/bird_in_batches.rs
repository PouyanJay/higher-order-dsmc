//! Bird's DSMC on several processors: the pairs of a step sorted into
//! batches, and the pairs of a batch made at once.

use std::sync::atomic::Ordering::Relaxed;
use std::sync::atomic::{AtomicU16, AtomicU64, AtomicUsize};

use hdsmc::at_once::{Apart, Hands, stream_of};
use hdsmc::gas::GasModel;
use hdsmc::random::Rng;
use hdsmc::step::{Cell, CollisionStep, Report, StepError};

use crate::bird::Bird;
use crate::pairs::{Remainder, begin, collide_two, pairs_of_a_step};

/// Bird's DSMC with the collisions of a step made on several processors.
///
/// The pairs of a step of Bird's scheme are made one after another,
/// because a later pair may hold a particle of an earlier one and is then
/// to find it as the earlier one left it. Most pairs do not: at a
/// collision fraction of 0.3 three in four hold two particles that no
/// earlier pair of the step holds. So the pairs are drawn first, all of
/// them, and sorted into batches: a pair goes into the batch after the
/// last batch that holds one of its two particles. No particle is in two
/// pairs of a batch, so the pairs of a batch are made at once, and the
/// batches one after another. Two pairs that hold the same particle are
/// made in the order they were drawn in, and two that do not can be made
/// in either order. So this is Bird's scheme, and no other.
///
/// # What is shared out, and what is not
///
/// The drawing of the pairs and the collisions of a batch are shared out
/// between the processors. The sorting is done by one of them: the batch
/// of a pair is known once those of the pairs before it are.
///
/// # The random numbers
///
/// Every run of pairs has random numbers of its own, set by its place and
/// not by the thread that works on it: a seed gives the same gas whatever
/// the number of processors. It does not give the gas that [`Bird`] gives
/// with that seed, since the random numbers are used in another order.
///
/// A cell of fewer particles than [`BirdInBatches::SMALLEST_CELL`], and a
/// cell of a mixture, is handed to [`Bird`] as it is.
#[derive(Debug)]
pub struct BirdInBatches {
    bird: Bird,
    processors: usize,
    smallest_cell: usize,
    run: usize,
    checked: bool,
    /// The pairs as they were drawn, each as its two particles side by
    /// side, and the batch of each.
    drawn: Vec<AtomicU64>,
    batch_of: Vec<AtomicU16>,
    /// For each particle the batches that hold it so far.
    held_by: Vec<u16>,
    /// The pairs of each batch of the last step.
    sizes: Vec<usize>,
    /// What each particle was last marked with, in a step that checks
    /// itself.
    marks: Vec<AtomicU64>,
    steps: u64,
    in_batches: bool,
}

impl BirdInBatches {
    /// A cell of fewer particles than this is handed to [`Bird`], unless
    /// [`BirdInBatches::from_cells_of`] says otherwise.
    pub const SMALLEST_CELL: usize = 1 << 14;

    /// The pairs that are made as one run, unless
    /// [`BirdInBatches::in_runs_of`] says otherwise.
    pub const RUN: usize = 1 << 12;

    /// Bird's scheme on one processor, with the bound as the gas model
    /// gives it.
    pub fn new() -> Self {
        Self {
            bird: Bird::new(),
            processors: 1,
            smallest_cell: Self::SMALLEST_CELL,
            run: Self::RUN,
            checked: false,
            drawn: Vec::new(),
            batch_of: Vec::new(),
            held_by: Vec::new(),
            sizes: Vec::new(),
            marks: Vec::new(),
            steps: 0,
            in_batches: false,
        }
    }

    /// Makes the collisions on `processors` processors.
    ///
    /// # Panics
    ///
    /// If `processors` is zero.
    pub fn on(mut self, processors: usize) -> Self {
        assert!(
            processors > 0,
            "a step is made on one processor at the least"
        );
        self.processors = processors;
        self
    }

    /// Multiplies the bound that the gas model gives by `margin`, as
    /// [`Bird::with_bound_margin`] does.
    ///
    /// # Panics
    ///
    /// If `margin` is below 1 or not finite.
    pub fn with_bound_margin(mut self, margin: f64) -> Self {
        self.bird = self.bird.with_bound_margin(margin);
        self
    }

    /// Sorts the pairs into batches in every cell of `particles` particles
    /// or more, where a cell of fewer is handed to [`Bird`].
    pub fn from_cells_of(mut self, particles: usize) -> Self {
        self.smallest_cell = particles;
        self
    }

    /// Makes the pairs in runs of `pairs`.
    ///
    /// # Panics
    ///
    /// If `pairs` is zero.
    pub fn in_runs_of(mut self, pairs: usize) -> Self {
        assert!(pairs > 0, "a run holds a pair at the least");
        self.run = pairs;
        self
    }

    /// Has every step look that no particle is in two pairs of a batch,
    /// which is what lets the pairs of a batch be made at once.
    pub fn checked(mut self) -> Self {
        self.checked = true;
        self
    }

    /// The processors that the collisions are made on.
    pub fn processors(&self) -> usize {
        self.processors
    }

    /// Whether the last step sorted its pairs into batches, and did not
    /// hand its cell to [`Bird`].
    pub fn was_in_batches(&self) -> bool {
        self.in_batches
    }

    /// The pairs of each batch of the last step, in the order that the
    /// batches were made in. Empty if the cell was handed to [`Bird`].
    pub fn batches(&self) -> &[usize] {
        &self.sizes
    }
}

impl Default for BirdInBatches {
    fn default() -> Self {
        Self::new()
    }
}

impl Clone for BirdInBatches {
    /// A step with the same settings. What a step keeps to work with is
    /// not copied.
    fn clone(&self) -> Self {
        Self {
            bird: self.bird.clone(),
            processors: self.processors,
            smallest_cell: self.smallest_cell,
            run: self.run,
            checked: self.checked,
            ..Self::new()
        }
    }
}

/// Two particles side by side in one number.
fn side_by_side(first: usize, second: usize) -> u64 {
    (first as u64) << 32 | second as u64
}

/// The two particles of a pair.
fn two_of(pair: u64) -> (usize, usize) {
    ((pair >> 32) as usize, (pair & 0xFFFF_FFFF) as usize)
}

/// Sorts pairs into batches: each into the batch after the last one that
/// holds one of its two particles. `held_by` is as long as the cell has
/// particles, and `batch_of` as there are pairs: it is filled with the
/// batch of each pair, and `sizes` with the pairs of each batch.
///
/// # Panics
///
/// If the pairs fall into more than 65 535 batches.
fn sort_into_batches(
    pairs: impl Iterator<Item = (usize, usize)>,
    held_by: &mut [u16],
    batch_of: &[AtomicU16],
    sizes: &mut Vec<usize>,
) {
    held_by.fill(0);
    sizes.clear();
    for ((first, second), batch_of) in pairs.zip(batch_of) {
        let batch = held_by[first].max(held_by[second]);
        assert!(batch < u16::MAX, "a step has 65 535 batches at the most");
        held_by[first] = batch + 1;
        held_by[second] = batch + 1;
        batch_of.store(batch, Relaxed);
        if usize::from(batch) >= sizes.len() {
            sizes.push(0);
        }
        sizes[usize::from(batch)] += 1;
    }
}

/// A piece of work that every thread takes parts of. Each is in as many
/// parts as the step has runs of pairs.
#[derive(Debug, Clone, Copy)]
enum Work {
    /// Draws the pairs of the step.
    Draw { pairs: usize, key: u64 },
    /// Makes the collisions of the pairs of one batch.
    Collide {
        batch: usize,
        pairs: usize,
        key: u64,
    },
}

/// One step in one cell, as the threads that make it see it.
struct Step<'a, G: ?Sized> {
    velocities: Apart<'a>,
    gas: &'a G,
    bound: f64,
    particles: usize,
    run: usize,
    /// The runs that the pairs of the step are in.
    runs: usize,
    drawn: &'a [AtomicU64],
    batch_of: &'a [AtomicU16],
    /// The marks of a step that checks itself, and the number of the step,
    /// moved up to leave room for the batch.
    marks: Option<(&'a [AtomicU64], u64)>,
    dummy_collisions: AtomicUsize,
    above_the_bound: AtomicUsize,
}

impl<G: GasModel + ?Sized> Step<'_, G> {
    /// One part of a piece of work: the run `run` of the pairs.
    fn part(&self, work: Work, run: usize) {
        let from = run * self.run;
        match work {
            Work::Draw { pairs, key } => {
                let mut rng = stream_of(key, run);
                let particles = self.particles as u64;
                for drawn in &self.drawn[from..pairs.min(from + self.run)] {
                    // Two particles of the cell that are not the same one,
                    // every such two as likely.
                    let first = rng.below(particles) as usize;
                    let mut second = rng.below(particles - 1) as usize;
                    if second >= first {
                        second += 1;
                    }
                    drawn.store(side_by_side(first, second), Relaxed);
                }
            }
            Work::Collide { batch, pairs, key } => {
                // The random numbers of the run are made when its first
                // pair of the batch is found: most runs have none in the
                // late batches.
                let mut rng = None;
                let mut report = Report {
                    bound: self.bound,
                    ..Report::default()
                };
                for place in from..pairs.min(from + self.run) {
                    if usize::from(self.batch_of[place].load(Relaxed)) != batch {
                        continue;
                    }
                    let rng = rng.get_or_insert_with(|| stream_of(key, batch * self.runs + run));
                    let (first, second) = two_of(self.drawn[place].load(Relaxed));
                    if let Some((marks, step)) = self.marks {
                        let mark = step | batch as u64;
                        for particle in [first, second] {
                            assert!(
                                marks[particle].swap(mark, Relaxed) != mark,
                                "particle {particle} is in two pairs of batch {batch}"
                            );
                        }
                    }
                    // SAFETY: no other thread reads or writes the
                    // velocities of these two particles while the pairs
                    // of this batch are made. A pair is put into the
                    // batch after the last one that holds either of its
                    // particles, so no particle is in two pairs of a
                    // batch, and the batches are made one after another.
                    // The step that checks itself, `checked`, looks at
                    // just this.
                    let velocities =
                        unsafe { (self.velocities.get(first), self.velocities.get(second)) };
                    let met = collide_two(velocities.0, velocities.1, self.gas, rng, &mut report);
                    if let Some((of_first, of_second)) = met {
                        // SAFETY: as above.
                        unsafe {
                            self.velocities.set(first, of_first);
                            self.velocities.set(second, of_second);
                        }
                    }
                }
                self.dummy_collisions
                    .fetch_add(report.dummy_collisions, Relaxed);
                self.above_the_bound
                    .fetch_add(report.above_the_bound, Relaxed);
            }
        }
    }
}

/// Makes a column as long as is needed, with `empty` in what is added.
fn make_room<T>(column: &mut Vec<T>, len: usize, empty: impl FnMut() -> T) {
    if column.len() < len {
        column.resize_with(len, empty);
    }
}

impl CollisionStep for BirdInBatches {
    type Memory = Remainder;

    fn collide<G: GasModel + ?Sized>(
        &mut self,
        cell: Cell<'_>,
        memory: &mut Remainder,
        time_step: f64,
        gas: &G,
        rng: &mut Rng,
    ) -> Result<Report, StepError> {
        let particles = cell.velocities.len();
        self.sizes.clear();
        if particles < self.smallest_cell.max(2) || gas.gases() > 1 {
            self.in_batches = false;
            return self.bird.collide(cell, memory, time_step, gas, rng);
        }
        let mut report = begin(
            &cell,
            time_step,
            gas,
            self.bird.bound_margin,
            f64::INFINITY,
            &mut self.bird.bounds,
        )?;
        self.in_batches = true;
        if report.collision_fraction == 0.0 {
            return Ok(report);
        }
        assert!(
            particles <= u32::MAX as usize,
            "a cell has 4 294 967 295 particles at the most"
        );
        let pairs = pairs_of_a_step(particles, report.collision_fraction, memory, rng);
        // The random numbers of the drawing and of the collisions.
        let keys = (rng.next_u64(), rng.next_u64());

        let run = self.run;
        let runs = pairs.div_ceil(run);
        make_room(&mut self.drawn, pairs, AtomicU64::default);
        make_room(&mut self.batch_of, pairs, AtomicU16::default);
        make_room(&mut self.held_by, particles, || 0);
        self.steps += 1;
        if self.checked {
            make_room(&mut self.marks, particles, AtomicU64::default);
        }

        let step = Step {
            velocities: Apart::new(cell.velocities),
            gas,
            bound: report.bound,
            particles,
            run,
            runs,
            drawn: &self.drawn,
            batch_of: &self.batch_of,
            marks: self.checked.then_some((&self.marks[..], self.steps << 16)),
            dummy_collisions: AtomicUsize::new(0),
            above_the_bound: AtomicUsize::new(0),
        };
        let hands = Hands::<Work>::new(self.processors);
        let (held_by, sizes) = (&mut self.held_by[..particles], &mut self.sizes);
        hands.at_work(
            || hands.follow(|work, part| step.part(work, part)),
            || {
                let all = |work: Work| hands.all(work, runs, |part| step.part(work, part));
                all(Work::Draw { pairs, key: keys.0 });
                // The sorting, by this thread alone.
                let drawn = step.drawn[..pairs]
                    .iter()
                    .map(|pair| two_of(pair.load(Relaxed)));
                sort_into_batches(drawn, held_by, step.batch_of, sizes);
                let key = keys.1;
                for batch in 0..sizes.len() {
                    all(Work::Collide { batch, pairs, key });
                }
            },
        );

        report.collisions = pairs;
        report.dummy_collisions = step.dummy_collisions.load(Relaxed);
        report.above_the_bound = step.above_the_bound.load(Relaxed);
        Ok(report)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The batches of some pairs.
    fn batches(pairs: &[(usize, usize)], particles: usize) -> (Vec<u16>, Vec<usize>) {
        let batch_of: Vec<AtomicU16> = pairs.iter().map(|_| AtomicU16::new(77)).collect();
        let mut sizes = vec![5; 3];
        let mut held_by = vec![9; particles];
        sort_into_batches(pairs.iter().copied(), &mut held_by, &batch_of, &mut sizes);
        let batch_of = batch_of.iter().map(|batch| batch.load(Relaxed)).collect();
        (batch_of, sizes)
    }

    #[test]
    fn a_pair_goes_into_the_batch_after_the_last_that_holds_one_of_its_two() {
        // 0-1 and 2-3 hold four particles. 1-2 waits for both, 0-4 for
        // the first alone, 4-2 for 1-2 and for 0-4, and 5-6 for none.
        let pairs = [(0, 1), (2, 3), (1, 2), (0, 4), (4, 2), (5, 6)];
        let (batch_of, sizes) = batches(&pairs, 7);
        assert_eq!(batch_of, [0, 0, 1, 1, 2, 0]);
        assert_eq!(sizes, [3, 2, 1]);
    }

    #[test]
    fn no_particle_is_in_two_pairs_of_a_batch_and_the_order_of_its_pairs_is_kept() {
        let mut rng = Rng::new(5);
        for (particles, drawn) in [(50, 400), (1000, 300), (3, 40), (2, 9)] {
            let pairs: Vec<(usize, usize)> = (0..drawn)
                .map(|_| {
                    let first = rng.below(particles) as usize;
                    let mut second = rng.below(particles - 1) as usize;
                    if second >= first {
                        second += 1;
                    }
                    (first, second)
                })
                .collect();
            let (batch_of, sizes) = batches(&pairs, particles as usize);
            assert_eq!(sizes.iter().sum::<usize>(), pairs.len());
            assert!(sizes.iter().all(|&size| size > 0));
            let shares = |a: (usize, usize), b: (usize, usize)| {
                a.0 == b.0 || a.0 == b.1 || a.1 == b.0 || a.1 == b.1
            };
            for later in 0..pairs.len() {
                // Of the earlier pairs that hold one of its particles,
                // the last batch: the pair is in the one after it, and so
                // after every one of them.
                let after = (0..later)
                    .filter(|&earlier| shares(pairs[earlier], pairs[later]))
                    .map(|earlier| batch_of[earlier] + 1)
                    .max()
                    .unwrap_or(0);
                assert_eq!(batch_of[later], after, "pair {later} of {particles}");
            }
        }
    }

    #[test]
    fn two_particles_are_read_back_as_they_were_set_side_by_side() {
        for (first, second) in [(0, 1), (4_000_000_000, 3), (17, 4_294_967_295)] {
            assert_eq!(two_of(side_by_side(first, second)), (first, second));
        }
    }
}
