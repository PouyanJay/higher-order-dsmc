//! The collisions of a round, made side by side on several processors.
//!
//! Within a round of H-DSMC no particle is in two pairs: a round takes its
//! particles out of the groups below it and puts them into its own, which
//! it does not draw on. So the collisions of a round do not wait for one
//! another, and can all be made at once. The pairs of Bird's scheme are
//! picked one after another from all the particles of the cell, and a
//! later pair may hold a particle of an earlier one.
//!
//! [`SideBySide`] is the collision step of [`HDsmc`] made that way. It
//! begins a step as [`HDsmc`] does, with the same bound, the same shares
//! and the same draws of every round. What differs is how the pairs of a
//! round are picked, so that this too can be done by many hands:
//!
//! 1. **The particles that leave a group are picked together.** The draws
//!    of a step say how many particles the rounds take out of each group.
//!    That many are picked out of the group, every such set as likely, and
//!    put in a random order, every order as likely. A round takes its
//!    particles from the front of that order. Every pair of a round is
//!    then as likely as any other, as when the pairs are drawn one by one.
//! 2. **The picking is done in blocks.** The members of a group are gone
//!    through in blocks of a fixed size. A member is picked with a
//!    probability a little above the share that is wanted, the same for
//!    every member, and thrown into one of several boxes, each as likely.
//!    The boxes are then shuffled, each on its own, and laid end to end:
//!    that is a random order of the picked, and its front, as long as
//!    wanted, is a random set in a random order. Should fewer be picked
//!    than wanted, which happens once in some thousand million times, it
//!    is done again: every set of the wanted number is as likely after
//!    that as before.
//! 3. **Every block, box and run of pairs has random numbers of its
//!    own**, set by its place and not by the thread that works on it. So
//!    a seed gives the same gas whatever the number of processors.
//! 4. **Particles that have met are kept apart afterwards.** The pairs of
//!    a round are looked through for two particles that have met in this
//!    step, which in a large cell is a pair in some steps and none in
//!    most. Such a pair changes partners with another pair of its round,
//!    picked at random.
//!
//! # Where it is used
//!
//! This is the step for a cell so large that its collisions are worth
//! sharing out: one cell that is the whole gas, as in Test 15 of the
//! article. A flow has many cells, and its cells do not wait for one
//! another whatever the scheme. A cell of fewer particles than
//! [`SideBySide::SMALLEST_CELL`], and a cell of a mixture, is handed to
//! [`HDsmc`] as it is, and comes back as that step leaves it.
//!
//! # How the work is shared out
//!
//! The threads, and the velocities of the cell as they hold them, are of
//! [`crate::at_once`], where the one `unsafe` code of the solver is.
//!
//! # What is not shared out
//!
//! The bound of the cell, the draws of the rounds, and the adding up of a
//! table between two passes of the picking are done by one thread. For
//! Maxwell molecules the bound is a constant; for other gases it is found
//! by going through the particles once.

use std::sync::Mutex;
use std::sync::atomic::Ordering::Relaxed;
use std::sync::atomic::{AtomicU32, AtomicU64, AtomicUsize};

use crate::at_once::{Apart, Hands, stream_of};
use crate::gas::GasModel;
use crate::probabilities::{Probabilities, Series};
use crate::random::Rng;
use crate::rounds::{Begun, Carry, DRAWS_OF_A_PARTNER, HDsmc, Plan, meet};
use crate::step::{Cell, CollisionStep, Report, StepError};

/// The sizes of the pieces that the work of a step is cut into. They are
/// fixed, and not set by the number of processors: the random numbers of a
/// piece are set by its place, so that a seed gives the same gas on any
/// machine.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Pieces {
    /// The members of a group that are gone through as one block.
    pub block: usize,
    /// The particles that a box holds, about: the boxes are as many as
    /// give each this number, rounded up to a power of two.
    pub in_a_box: usize,
    /// The pairs that are made as one run.
    pub run: usize,
    /// How many more particles than are wanted of a group are picked on
    /// average, in spreads of the number picked. With 6 the picked are too
    /// few once in some thousand million times, and it is done again;
    /// with less to spare it is done again more often. What is taken in
    /// the end is as likely either way.
    pub spare: f64,
}

impl Pieces {
    /// The sizes that [`SideBySide`] has unless told otherwise.
    pub const USUAL: Self = Self {
        block: 1 << 16,
        in_a_box: 1 << 14,
        run: 1 << 12,
        spare: 6.0,
    };
}

/// The most boxes of one picking: the box of a member is drawn from 16
/// random bits.
const MOST_BOXES: usize = 1 << 16;

/// The collision step of H-DSMC with the collisions of every round made
/// side by side, on as many processors as it is given.
///
/// What a seed gives does not depend on that number. It is not what
/// [`HDsmc`] gives with the same seed: the pairs are picked in another
/// way, each as likely as there, with other random numbers.
#[derive(Debug)]
pub struct SideBySide<P> {
    /// The step that makes its collisions one by one: it begins every
    /// step, and takes the cells that are not shared out.
    one_by_one: HDsmc<P>,
    processors: usize,
    smallest_cell: usize,
    pieces: Pieces,
    checked: bool,

    // What follows is kept between calls only to save the making of it.
    /// For each group, the particles picked to leave it, in the order in
    /// which the rounds take them: each with its place among the members
    /// of its group.
    taken: Vec<WideColumn>,
    /// The particles of each group, pair by pair, as its round made them.
    members: Vec<Column>,
    /// For each group whose particles may meet kin, the family of each of
    /// its pairs: every particle that the two depend on, in rising order.
    families: Vec<Column>,
    /// The picked members of each block, by their places, with the box of
    /// each.
    staged: WideColumn,
    /// How many each block picked.
    staged_in: Column,
    /// For each block and box, how many the block threw into the box, and
    /// then where in the order the first of them goes.
    thrown: Column,
    /// Where each box starts in the order.
    box_starts: Column,
    /// For each particle, the last round that it was in a pair of: looked
    /// at only by a step that checks itself.
    marks: Vec<AtomicU64>,
    /// The steps made, to tell the marks of one step from those of another.
    steps: u64,
    /// The pairs of each round of the last cell, by the groups that they
    /// are of.
    rounds: Vec<Vec<Kind>>,
    /// The collisions made in each round of the last cell.
    made: Vec<usize>,
    /// The particles of the last cell, and whether its collisions were
    /// made side by side.
    last: (usize, bool),
}

impl SideBySide<Series> {
    /// H-DSMC of the given order, Eq. (22), on one processor until
    /// [`SideBySide::on`] says otherwise.
    ///
    /// # Panics
    ///
    /// If `order` is zero or above 65 535.
    pub fn of_order(order: usize) -> Self {
        Self::new(Series::new(order))
    }
}

impl<P: Probabilities> SideBySide<P> {
    /// A cell of fewer particles is handed to [`HDsmc`]: its collisions
    /// are not worth sharing out, and in a cell of few particles the
    /// partners that have met are many, which that step is made for.
    pub const SMALLEST_CELL: usize = 1 << 14;

    /// The collision step that samples the groups with the given table of
    /// probabilities, on one processor until [`SideBySide::on`] says
    /// otherwise.
    ///
    /// # Panics
    ///
    /// If the highest group of the table is zero or above 65 535.
    pub fn new(probabilities: P) -> Self {
        let one_by_one = HDsmc::new(probabilities);
        let highest_group = one_by_one.probabilities().highest_group();
        let columns = || (0..=highest_group).map(|_| Column::default()).collect();
        let wide = (0..=highest_group).map(|_| WideColumn::default()).collect();
        Self {
            one_by_one,
            processors: 1,
            smallest_cell: Self::SMALLEST_CELL,
            pieces: Pieces::USUAL,
            checked: false,
            taken: wide,
            members: columns(),
            families: columns(),
            staged: WideColumn::default(),
            staged_in: Column::default(),
            thrown: Column::default(),
            box_starts: Column::default(),
            marks: Vec::new(),
            steps: 0,
            rounds: vec![Vec::new(); highest_group + 1],
            made: vec![0; highest_group],
            last: (0, false),
        }
    }

    /// Makes the collisions on this many processors: on this many threads,
    /// the one that calls among them. The gas that a seed gives is the
    /// same for any number.
    ///
    /// # Panics
    ///
    /// If `processors` is zero.
    pub fn on(mut self, processors: usize) -> Self {
        assert!(processors > 0, "a step is made on one processor at least");
        self.processors = processors;
        self
    }

    /// Multiplies the bound that the gas model gives by `margin`, as
    /// [`HDsmc::with_bound_margin`] does.
    ///
    /// # Panics
    ///
    /// If `margin` is below 1 or not finite.
    pub fn with_bound_margin(mut self, margin: f64) -> Self {
        self.one_by_one = self.one_by_one.with_bound_margin(margin);
        self
    }

    /// Shares out the collisions of a cell of this many particles or more,
    /// where [`SideBySide::SMALLEST_CELL`] is the least otherwise. In a
    /// cell of few particles the step is not what its order promises:
    /// this is for looking at such cells.
    ///
    /// # Panics
    ///
    /// If `particles` is below 2.
    pub fn from_cells_of(mut self, particles: usize) -> Self {
        assert!(particles >= 2, "a cell of one particle has no collisions");
        self.smallest_cell = particles;
        self
    }

    /// Cuts the work into pieces of other sizes than [`Pieces::USUAL`].
    /// The gas that a seed gives depends on them.
    ///
    /// # Panics
    ///
    /// If one of the sizes is zero, or `spare` is below zero.
    pub fn in_pieces(mut self, pieces: Pieces) -> Self {
        assert!(
            pieces.block > 0 && pieces.in_a_box > 0 && pieces.run > 0 && pieces.spare >= 0.0,
            "a piece of work holds something, and what is picked to spare is not below nothing"
        );
        self.pieces = pieces;
        self
    }

    /// Has every step check, as it goes, that no particle is in two pairs
    /// of a round, which is what lets its collisions be made at once.
    ///
    /// # Panics
    ///
    /// A step that finds such a particle panics.
    pub fn checked(mut self) -> Self {
        self.checked = true;
        self
    }

    /// The number of processors that the collisions are made on.
    pub fn processors(&self) -> usize {
        self.processors
    }

    /// The table of probabilities of this step.
    pub fn probabilities(&self) -> &P {
        self.one_by_one.probabilities()
    }

    /// Whether the collisions of the last cell were made side by side: it
    /// was large enough, and of one gas.
    pub fn was_side_by_side(&self) -> bool {
        self.last.1
    }

    /// The collisions made in each round of the last cell. Round `k` is at
    /// index `k - 1`.
    pub fn collisions_per_round(&self) -> &[usize] {
        if self.last.1 {
            &self.made
        } else {
            self.one_by_one.collisions_per_round()
        }
    }

    /// The pairs of a round of the last cell, in the order in which they
    /// are numbered. Nothing, for a cell whose collisions were not made
    /// side by side.
    pub fn pairs_of_round(&self, round: usize) -> Vec<(usize, usize)> {
        if !self.last.1 || round == 0 || round > self.made.len() {
            return Vec::new();
        }
        (0..self.made[round - 1])
            .map(|pair| {
                let members = &self.members[round];
                (
                    members.get(2 * pair) as usize,
                    members.get(2 * pair + 1) as usize,
                )
            })
            .collect()
    }

    /// The group of each particle of the last cell at the end of its step,
    /// in the order of the cell.
    pub fn groups(&self) -> Vec<u16> {
        if !self.last.1 {
            return self.one_by_one.groups().to_vec();
        }
        let mut groups = vec![0; self.last.0];
        // A particle is in the group of the last round that paired it.
        for (round, &made) in self.made.iter().enumerate() {
            for at in 0..2 * made {
                groups[self.members[round + 1].get(at) as usize] = round as u16 + 1;
            }
        }
        groups
    }
}

impl<P: Probabilities + Clone> Clone for SideBySide<P> {
    /// The same step, with nothing kept of the cells that this one has
    /// seen.
    fn clone(&self) -> Self {
        let mut step = Self::new(self.one_by_one.probabilities().clone())
            .on(self.processors)
            .with_bound_margin(self.one_by_one.bound_margin())
            .from_cells_of(self.smallest_cell)
            .in_pieces(self.pieces);
        step.checked = self.checked;
        step
    }
}

impl<P: Probabilities> CollisionStep for SideBySide<P> {
    type Memory = Carry;

    fn collide<G: GasModel + ?Sized>(
        &mut self,
        cell: Cell<'_>,
        memory: &mut Carry,
        time_step: f64,
        gas: &G,
        rng: &mut Rng,
    ) -> Result<Report, StepError> {
        let particles = cell.velocities.len();
        if particles < self.smallest_cell || gas.gases() > 1 {
            self.last = (particles, false);
            return self.one_by_one.collide(cell, memory, time_step, gas, rng);
        }
        assert!(
            u32::try_from(particles).is_ok(),
            "a cell holds 2^32 - 1 particles at most"
        );
        assert!(cell.gases.is_empty(), "one gas has no names of gases");

        let Begun {
            mut report, rounds, ..
        } = self.one_by_one.begin(
            cell.velocities,
            cell.number_density,
            cell.gases,
            memory,
            time_step,
            gas,
            rng,
        )?;
        self.last = (particles, true);
        self.made.fill(0);
        if !rounds {
            return Ok(report);
        }

        let highest_group = self.made.len();
        let plan = &self.one_by_one.plan;
        lay_out_the_rounds(plan, highest_group, &mut self.rounds);
        // The particles of group `j` may meet kin if a round pairs them
        // with a group other than group 0: from the round `j + 2` on.
        let keeps_family = |group: usize| group >= 1 && group + 2 <= highest_group;

        // Room for what the step writes.
        let mut most_staged = particles;
        let mut most_thrown = 0;
        let mut most_boxes = 0;
        for group in 0..highest_group {
            let members = if group == 0 {
                particles
            } else {
                2 * plan.counts[group]
            };
            if plan.demand[group] > 0 {
                let picking = Picking::of(members, plan.demand[group], self.pieces);
                self.taken[group].make_room(members);
                most_staged = most_staged.max(members);
                most_thrown = most_thrown.max(picking.blocks * picking.boxes);
                most_boxes = most_boxes.max(picking.boxes);
            }
        }
        for round in 1..=highest_group {
            self.members[round].make_room(2 * plan.counts[round]);
            if keeps_family(round) {
                self.families[round].make_room((round + 1) * plan.counts[round]);
            }
            self.made[round - 1] = plan.counts[round];
        }
        self.staged.make_room(most_staged);
        self.staged_in
            .make_room(most_staged.div_ceil(self.pieces.block));
        self.thrown.make_room(most_thrown);
        self.box_starts.make_room(most_boxes + 1);
        self.steps += 1;
        if self.checked && self.marks.len() < particles {
            self.marks.resize_with(particles, AtomicU64::default);
        }

        let step = Step {
            velocities: Apart::new(cell.velocities),
            gas,
            bound: report.bound,
            particles,
            highest_group,
            pieces: self.pieces,
            plan,
            rounds: &self.rounds,
            taken: &self.taken,
            members: &self.members,
            families: &self.families,
            staged: &self.staged,
            staged_in: &self.staged_in,
            thrown: &self.thrown,
            box_starts: &self.box_starts,
            marks: self.checked.then_some((&self.marks[..], self.steps << 16)),
            hands: Hands::new(self.processors),
            dummy_collisions: AtomicUsize::new(0),
            above_the_bound: AtomicUsize::new(0),
            kin: Mutex::new(Vec::new()),
        };
        let follow = || {
            let bench = &mut Bench::default();
            step.hands.follow(|work, part| step.part(work, part, bench));
        };
        let kin_paired = step.hands.at_work(follow, || step.lead(rng));

        report.collisions = self.made.iter().sum();
        report.dummy_collisions = step.dummy_collisions.load(Relaxed);
        report.above_the_bound = step.above_the_bound.load(Relaxed);
        report.kin_paired = kin_paired;
        Ok(report)
    }
}

/// The pairs of a round that are of the same two groups: one particle of
/// the group `low` and one of the group `high`, which together with the
/// two collisions that they carry make the round.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Kind {
    low: usize,
    high: usize,
    /// Where in the order of its group the first particle of these pairs
    /// stands, for each of the two groups.
    from_low: usize,
    from_high: usize,
    /// The pairs.
    pairs: usize,
    /// The number of the first of them among the pairs of the round.
    first: usize,
}

impl Kind {
    /// Where the two particles of a pair stand: the group and the place
    /// in its order, for each.
    fn places(&self, pair: usize) -> [(usize, usize); 2] {
        if self.low == self.high {
            [
                (self.low, self.from_low + 2 * pair),
                (self.low, self.from_low + 2 * pair + 1),
            ]
        } else {
            [
                (self.low, self.from_low + pair),
                (self.high, self.from_high + pair),
            ]
        }
    }
}

/// Sorts the pairs of every round by the groups that they are of, and
/// gives each kind its part of the order of its groups.
///
/// The draws of a round say for each collision the group `l` of one of its
/// particles; the other is of the group `k - 1 - l`. The collisions of a
/// round are as many of each kind as were drawn, and which of them is
/// which does not matter.
fn lay_out_the_rounds(plan: &Plan, highest_group: usize, rounds: &mut [Vec<Kind>]) {
    let mut taken = vec![0; highest_group + 1];
    let mut drawn = Vec::new();
    for round in 1..=highest_group {
        drawn.clear();
        drawn.resize(round, 0);
        if round == 1 {
            drawn[0] = plan.counts[1];
        } else {
            // Counted one `l` at a time, which goes through the draws many
            // at once.
            for (l, drawn) in drawn.iter_mut().enumerate() {
                *drawn = plan.draws[round]
                    .iter()
                    .filter(|&&draw| usize::from(draw) == l)
                    .count();
            }
        }

        rounds[round].clear();
        let mut first = 0;
        for low in 0..=(round - 1) / 2 {
            let high = round - 1 - low;
            let pairs = if low == high {
                drawn[low]
            } else {
                drawn[low] + drawn[high]
            };
            if pairs == 0 {
                continue;
            }
            rounds[round].push(Kind {
                low,
                high,
                from_low: taken[low],
                from_high: taken[high],
                pairs,
                first,
            });
            if low == high {
                taken[low] += 2 * pairs;
            } else {
                taken[low] += pairs;
                taken[high] += pairs;
            }
            first += pairs;
        }
        debug_assert_eq!(first, plan.counts[round]);
    }
    debug_assert_eq!(taken[..highest_group], plan.demand[..highest_group]);
}

/// How the particles that leave a group are picked.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Picking {
    /// A member is picked with this probability, in parts of 256: all of
    /// them are at 256.
    share: u32,
    /// The boxes: a power of two.
    boxes: usize,
    /// The blocks that the members are gone through in.
    blocks: usize,
}

impl Picking {
    /// For `wanted` out of `members`: each is picked with a probability
    /// that leaves `wanted` and some to spare picked on average, rounded
    /// up to a part of 256.
    fn of(members: usize, wanted: usize, pieces: Pieces) -> Self {
        let with_room = wanted as f64 + pieces.spare * (wanted as f64).sqrt() + 16.0;
        let share = if with_room >= members as f64 {
            256
        } else {
            ((with_room / members as f64 * 256.0).ceil() as u32).min(256)
        };
        let picked = members / 256 * share as usize;
        Self {
            share,
            boxes: (picked / pieces.in_a_box)
                .max(1)
                .next_power_of_two()
                .min(MOST_BOXES),
            blocks: members.div_ceil(pieces.block),
        }
    }

    /// Sixty-four random bits, each set with the probability of the
    /// picking and none depending on another: one for each of 64 members.
    ///
    /// The probability is a sum of halves, quarters and so on to parts of
    /// 256. Taken from the smallest part up, a part that is in the sum
    /// sets a bit that a fair coin sets, and one that is not clears a bit
    /// that the coin clears: each halves what was there and the first adds
    /// a half.
    fn coins(&self, rng: &mut Rng) -> u64 {
        if self.share >= 256 {
            return u64::MAX;
        }
        let mut coins = 0;
        for part in self.share.trailing_zeros()..8 {
            let fair = rng.next_u64();
            coins = if self.share >> part & 1 == 1 {
                fair | coins
            } else {
                fair & coins
            };
        }
        coins
    }
}

/// A piece of work that every thread takes parts of.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Work {
    /// Picks members of a group, block by block, and counts how many each
    /// block throws into each box.
    Pick {
        group: usize,
        members: usize,
        picking: Picking,
        key: u64,
    },
    /// Puts the picked of each block into their boxes.
    Throw { group: usize, picking: Picking },
    /// Shuffles each box that has a part in the first `wanted`.
    Shuffle {
        group: usize,
        wanted: usize,
        key: u64,
    },
    /// Looks through the pairs of a round for particles that have met.
    FindKin { round: usize },
    /// Makes the collisions of a round.
    Collide { round: usize, key: u64 },
}

/// One step in one cell, as the threads that make it see it.
struct Step<'a, G: ?Sized> {
    velocities: Apart<'a>,
    gas: &'a G,
    bound: f64,
    particles: usize,
    highest_group: usize,
    pieces: Pieces,
    plan: &'a Plan,
    rounds: &'a [Vec<Kind>],
    taken: &'a [WideColumn],
    members: &'a [Column],
    families: &'a [Column],
    staged: &'a WideColumn,
    staged_in: &'a Column,
    thrown: &'a Column,
    box_starts: &'a Column,
    /// The marks of a step that checks itself, and the number of the step,
    /// moved up to leave room for the round.
    marks: Option<(&'a [AtomicU64], u64)>,

    /// The threads that share out the work.
    hands: Hands<Work>,

    dummy_collisions: AtomicUsize,
    above_the_bound: AtomicUsize,
    /// The pairs of the round at hand whose particles have met: the kind
    /// and the pair.
    kin: Mutex<Vec<(usize, usize)>>,
}

/// What a thread keeps to work with, so as not to make it anew for every
/// part.
#[derive(Default)]
struct Bench {
    counts: Vec<u32>,
    taken: Vec<u64>,
    family: [Vec<u32>; 2],
}

impl<G: GasModel + ?Sized> Step<'_, G> {
    /// The step, as the thread that was called makes it: the work that is
    /// done by one, and the handing out of the rest.
    ///
    /// Returns the pairs of two particles that had met and were paired
    /// for want of any other partner.
    fn lead(&self, rng: &mut Rng) -> usize {
        let bench = &mut Bench::default();
        let plan = self.plan;
        let mut kin_paired = 0;
        self.pick(0, self.particles, plan.demand[0], rng, bench);
        for round in 1..=self.highest_group {
            if round >= 2 {
                // The group of the round before is complete: the particles
                // that the rounds from here on take out of it are picked.
                let below = round - 1;
                self.pick(
                    below,
                    2 * plan.counts[below],
                    plan.demand[below],
                    rng,
                    bench,
                );
            }
            let pairs = plan.counts[round];
            if pairs == 0 {
                continue;
            }
            let runs = pairs.div_ceil(self.pieces.run);
            if self.rounds[round].iter().any(|kind| kind.low >= 1) {
                kin_paired += self.keep_kin_apart(round, runs, rng, bench);
            }
            let key = rng.next_u64();
            self.all_hands(Work::Collide { round, key }, runs, bench);
        }
        kin_paired
    }

    /// Picks `wanted` of the members of a group, every such set as likely,
    /// and leaves them at the front of the order of the group, every order
    /// as likely.
    fn pick(&self, group: usize, members: usize, wanted: usize, rng: &mut Rng, bench: &mut Bench) {
        if wanted == 0 {
            return;
        }
        debug_assert!(wanted <= members);
        let picking = Picking::of(members, wanted, self.pieces);
        loop {
            let key = rng.next_u64();
            let work = Work::Pick {
                group,
                members,
                picking,
                key,
            };
            self.all_hands(work, picking.blocks, bench);

            // Where in the order each block puts what it throws into each
            // box: the boxes one after another, and within a box the
            // blocks.
            let mut picked = 0;
            for in_box in 0..picking.boxes {
                self.box_starts.set(in_box, picked);
                for block in 0..picking.blocks {
                    let at = block * picking.boxes + in_box;
                    let thrown = self.thrown.get(at);
                    self.thrown.set(at, picked);
                    picked += thrown;
                }
            }
            self.box_starts.set(picking.boxes, picked);
            // Too few: all of it is done again, which leaves every set of
            // `wanted` as likely as it was.
            if picked as usize >= wanted {
                break;
            }
        }
        self.all_hands(Work::Throw { group, picking }, picking.blocks, bench);
        let key = rng.next_u64();
        let work = Work::Shuffle { group, wanted, key };
        self.all_hands(work, picking.boxes, bench);
    }

    /// Finds the pairs of a round whose two particles have met in this
    /// step, and has each change partners with another pair of its kind,
    /// picked at random among those that leave no two such together.
    ///
    /// Returns the pairs for which there was none.
    fn keep_kin_apart(&self, round: usize, runs: usize, rng: &mut Rng, bench: &mut Bench) -> usize {
        self.all_hands(Work::FindKin { round }, runs, bench);
        let mut found = std::mem::take(&mut *self.kin.lock().expect("a thread failed"));
        // In the order of the pairs, whichever thread found them first.
        found.sort_unstable();

        let mut kin_paired = 0;
        for &(kind, pair) in &found {
            let kind = &self.rounds[round][kind];
            // It may have changed partners already, with one before it.
            if !self.is_kin(kind, pair, pair, bench) {
                continue;
            }
            let apart = |other: usize, bench: &mut Bench| {
                other != pair
                    && !self.is_kin(kind, pair, other, bench)
                    && !self.is_kin(kind, other, pair, bench)
            };
            let other = (0..DRAWS_OF_A_PARTNER)
                .map(|_| rng.below(kind.pairs as u64) as usize)
                .find(|&other| apart(other, bench))
                // Nearly every pair of the kind is kin to this one: they
                // are looked through one by one.
                .or_else(|| (0..kind.pairs).find(|&other| apart(other, bench)));
            match other {
                Some(other) => {
                    let (group, mine) = kind.places(pair)[1];
                    let (_, theirs) = kind.places(other)[1];
                    let (a, b) = (self.taken[group].get(mine), self.taken[group].get(theirs));
                    self.taken[group].set(mine, b);
                    self.taken[group].set(theirs, a);
                }
                None => kin_paired += 1,
            }
        }
        found.clear();
        *self.kin.lock().expect("a thread failed") = found;
        kin_paired
    }

    /// Whether the first particle of one pair of a kind has met the second
    /// particle of another, or of the same.
    fn is_kin(&self, kind: &Kind, first_of: usize, second_of: usize, bench: &mut Bench) -> bool {
        let (low, at) = kind.places(first_of)[0];
        let first = self.taken[low].get(at);
        let (high, at) = kind.places(second_of)[1];
        let second = self.taken[high].get(at);
        let [mine, theirs] = &mut bench.family;
        self.family(low, first, mine);
        self.family(high, second, theirs);
        share_a_member(mine, theirs)
    }

    /// The family of a particle that was taken out of a group: every
    /// particle that its velocity depends on, in rising order. It is that
    /// of the pair of its group that the particle is of, which its place
    /// among the members of the group says.
    fn family(&self, group: usize, taken: u64, family: &mut Vec<u32>) {
        family.clear();
        if group == 0 {
            // It has met no one.
            family.push(particle_of(taken));
            return;
        }
        let width = group + 1;
        let from = place_of(taken) / 2 * width;
        family.extend((from..from + width).map(|at| self.families[group].get(at)));
    }

    /// Hands a piece of work to every thread, takes parts of it too, and
    /// comes back when all of it is done.
    fn all_hands(&self, work: Work, parts: usize, bench: &mut Bench) {
        self.hands
            .all(work, parts, |part| self.part(work, part, bench));
    }

    /// One part of a piece of work.
    fn part(&self, work: Work, part: usize, bench: &mut Bench) {
        match work {
            Work::Pick {
                group,
                members,
                picking,
                key,
            } => self.pick_in_a_block(group, members, picking, key, part, bench),
            Work::Throw { group, picking } => self.throw_a_block(group, picking, part, bench),
            Work::Shuffle { group, wanted, key } => {
                self.shuffle_a_box(group, wanted, key, part, bench)
            }
            Work::FindKin { round } => self.find_kin_in_a_run(round, part, bench),
            Work::Collide { round, key } => self.collide_a_run(round, key, part, bench),
        }
    }

    /// Goes through one block of the members of a group, 64 at a time.
    /// Each member is picked or not by a coin of its own, and each of the
    /// picked has a box drawn for it. They are set down by their places,
    /// with their boxes, and counted box by box.
    fn pick_in_a_block(
        &self,
        group: usize,
        members: usize,
        picking: Picking,
        key: u64,
        block: usize,
        bench: &mut Bench,
    ) {
        let _ = group;
        let from = block * self.pieces.block;
        let to = (from + self.pieces.block).min(members);
        let last_box = picking.boxes as u64 - 1;
        let counts = &mut bench.counts;
        counts.clear();
        counts.resize(picking.boxes, 0);

        let mut rng = stream_of(key, block);
        // Sixteen random bits for the box of each of the picked.
        let (mut bits, mut boxes_left) = (0, 0);
        let mut picked = 0;
        let mut place = from;
        while place < to {
            let here = (to - place).min(64);
            let mut coins = picking.coins(&mut rng);
            if here < 64 {
                coins &= (1 << here) - 1;
            }
            while coins != 0 {
                let at = place + coins.trailing_zeros() as usize;
                coins &= coins - 1;
                if boxes_left == 0 {
                    bits = rng.next_u64();
                    boxes_left = 4;
                }
                let in_box = bits & last_box;
                bits >>= 16;
                boxes_left -= 1;
                counts[in_box as usize] += 1;
                self.staged.set(from + picked, in_box << 32 | at as u64);
                picked += 1;
            }
            place += here;
        }

        for (in_box, &count) in counts.iter().enumerate() {
            self.thrown.set(block * picking.boxes + in_box, count);
        }
        self.staged_in.set(block, picked as u32);
    }

    /// Puts the picked of one block into the order of the group, each at
    /// the next free place of its box.
    fn throw_a_block(&self, group: usize, picking: Picking, block: usize, bench: &mut Bench) {
        let next = &mut bench.counts;
        next.clear();
        next.extend(
            (0..picking.boxes).map(|in_box| self.thrown.get(block * picking.boxes + in_box)),
        );
        let from = block * self.pieces.block;
        for at in from..from + self.staged_in.get(block) as usize {
            let staged = self.staged.get(at);
            let in_box = (staged >> 32) as usize;
            let place = staged as u32;
            // In group 0 the members are the particles of the cell, in
            // their order.
            let particle = if group == 0 {
                place
            } else {
                self.members[group].get(place as usize)
            };
            let taken = u64::from(place) << 32 | u64::from(particle);
            self.taken[group].set(next[in_box] as usize, taken);
            next[in_box] += 1;
        }
    }

    /// Shuffles one box, every order as likely. A box that begins beyond
    /// the particles that are wanted is left as it is: none of it is
    /// taken.
    fn shuffle_a_box(
        &self,
        group: usize,
        wanted: usize,
        key: u64,
        in_box: usize,
        bench: &mut Bench,
    ) {
        let from = self.box_starts.get(in_box) as usize;
        let to = self.box_starts.get(in_box + 1) as usize;
        if from >= wanted {
            return;
        }
        let order = &self.taken[group];
        let taken = &mut bench.taken;
        taken.clear();
        taken.extend((from..to).map(|at| order.get(at)));
        let mut rng = stream_of(key, in_box);
        for last in (1..taken.len()).rev() {
            taken.swap(last, rng.below(last as u64 + 1) as usize);
        }
        for (at, &taken) in (from..to).zip(taken.iter()) {
            order.set(at, taken);
        }
    }

    /// The two particles of a pair of a kind, as they were taken out of
    /// their groups.
    fn pair(&self, kind: &Kind, pair: usize) -> (u64, u64) {
        let [(low, first), (high, second)] = kind.places(pair);
        (self.taken[low].get(first), self.taken[high].get(second))
    }

    /// The pairs of one run of a round, with the kind of each.
    fn run(&self, round: usize, run: usize) -> impl Iterator<Item = (usize, &Kind, usize)> {
        let kinds = &self.rounds[round];
        let from = run * self.pieces.run;
        let to = (from + self.pieces.run).min(self.plan.counts[round]);
        let mut at = kinds.partition_point(|kind| kind.first + kind.pairs <= from);
        (from..to).map(move |pair| {
            while pair >= kinds[at].first + kinds[at].pairs {
                at += 1;
            }
            (at, &kinds[at], pair)
        })
    }

    /// Looks through one run of the pairs of a round for two particles
    /// that have met. A particle of group 0 has met no one.
    fn find_kin_in_a_run(&self, round: usize, run: usize, bench: &mut Bench) {
        for (at, kind, pair) in self.run(round, run) {
            let pair = pair - kind.first;
            if kind.low >= 1 && self.is_kin(kind, pair, pair, bench) {
                self.kin.lock().expect("a thread failed").push((at, pair));
            }
        }
    }

    /// Makes the collisions of one run of the pairs of a round, and sets
    /// the pairs down as the members of its group.
    fn collide_a_run(&self, round: usize, key: u64, run: usize, bench: &mut Bench) {
        let mut rng = stream_of(key, run);
        let mut report = Report::default();
        let keeps_family = round + 2 <= self.highest_group;
        let members = &self.members[round];
        for (_, kind, pair) in self.run(round, run) {
            let taken = self.pair(kind, pair - kind.first);
            let first = particle_of(taken.0) as usize;
            let second = particle_of(taken.1) as usize;
            if let Some((marks, step)) = self.marks {
                let mark = step | round as u64;
                for particle in [first, second] {
                    assert!(
                        marks[particle].swap(mark, Relaxed) != mark,
                        "particle {particle} is in two pairs of round {round}"
                    );
                }
            }

            // SAFETY: no other thread reads or writes the velocities of
            // these two particles while the collisions of this round are
            // made. Every pair of the round is two places in the orders
            // of the groups below it, no place is of two pairs, and no
            // particle stands at two places: an order holds each member
            // of its group once, and a particle is a member of one group.
            // The step that checks itself, `checked`, looks at just this.
            let velocities = unsafe { (self.velocities.get(first), self.velocities.get(second)) };
            let met = meet(
                velocities.0,
                velocities.1,
                self.bound,
                self.gas,
                &mut rng,
                &mut report,
            );
            if let Some((of_first, of_second)) = met {
                // SAFETY: as above.
                unsafe {
                    self.velocities.set(first, of_first);
                    self.velocities.set(second, of_second);
                }
            }

            members.set(2 * pair, first as u32);
            members.set(2 * pair + 1, second as u32);
            if keeps_family && kind.high == 0 {
                // Two particles that have met no one: they are the family.
                let families = &self.families[round];
                families.set(2 * pair, first.min(second) as u32);
                families.set(2 * pair + 1, first.max(second) as u32);
            } else if keeps_family {
                // The family of the pair is the two families together.
                let [mine, theirs] = &mut bench.family;
                self.family(kind.low, taken.0, mine);
                self.family(kind.high, taken.1, theirs);
                let width = round + 1;
                let mut written = 0;
                let (mut i, mut j) = (0, 0);
                let mut last = 0;
                while i < mine.len() || j < theirs.len() {
                    let next = match (mine.get(i), theirs.get(j)) {
                        (Some(&a), Some(&b)) if a <= b => {
                            i += 1;
                            j += usize::from(a == b);
                            a
                        }
                        (Some(&a), None) => {
                            i += 1;
                            a
                        }
                        (_, Some(&b)) => {
                            j += 1;
                            b
                        }
                        (None, None) => unreachable!("one of the two has a member left"),
                    };
                    // A member that both have, which two kin that were
                    // paired all the same do, is written once.
                    if written == 0 || next != last {
                        self.families[round].set(pair * width + written, next);
                        written += 1;
                        last = next;
                    }
                }
                for at in written..width {
                    self.families[round].set(pair * width + at, last);
                }
            }
        }
        self.dummy_collisions
            .fetch_add(report.dummy_collisions, Relaxed);
        self.above_the_bound
            .fetch_add(report.above_the_bound, Relaxed);
    }
}

/// Whether two families, each in rising order, share a member.
fn share_a_member(first: &[u32], second: &[u32]) -> bool {
    let (mut i, mut j) = (0, 0);
    while i < first.len() && j < second.len() {
        match first[i].cmp(&second[j]) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
            std::cmp::Ordering::Equal => return true,
        }
    }
    false
}

/// The particle that was taken out of a group.
fn particle_of(taken: u64) -> u32 {
    taken as u32
}

/// Its place among the members of its group.
fn place_of(taken: u64) -> usize {
    (taken >> 32) as usize
}

/// Whole numbers that several threads write at once, each at places of its
/// own. It grows and never shrinks: what is beyond the part in use is left
/// over from an earlier step.
#[derive(Debug, Default)]
struct Column {
    cells: Vec<AtomicU32>,
}

impl Column {
    fn make_room(&mut self, len: usize) {
        if self.cells.len() < len {
            self.cells.resize_with(len, AtomicU32::default);
        }
    }

    fn get(&self, at: usize) -> u32 {
        self.cells[at].load(Relaxed)
    }

    fn set(&self, at: usize, value: u32) {
        self.cells[at].store(value, Relaxed);
    }
}

/// A [`Column`] of numbers twice as long.
#[derive(Debug, Default)]
struct WideColumn {
    cells: Vec<AtomicU64>,
}

impl WideColumn {
    fn make_room(&mut self, len: usize) {
        if self.cells.len() < len {
            self.cells.resize_with(len, AtomicU64::default);
        }
    }

    fn get(&self, at: usize) -> u64 {
        self.cells[at].load(Relaxed)
    }

    fn set(&self, at: usize, value: u64) {
        self.cells[at].store(value, Relaxed);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_coin_is_set_with_the_probability_of_its_picking_and_none_depends_on_another() {
        let mut rng = Rng::new(3);
        for share in [1, 2, 3, 37, 77, 128, 200, 255, 256] {
            let picking = Picking {
                share,
                boxes: 1,
                blocks: 1,
            };
            let words = 40_000;
            let mut set = [0_u32; 64];
            // How often a coin and the one after it are both set.
            let mut both = 0_u32;
            for _ in 0..words {
                let coins = picking.coins(&mut rng);
                for (at, set) in set.iter_mut().enumerate() {
                    *set += (coins >> at & 1) as u32;
                }
                both += (coins & coins >> 1).count_ones();
            }
            let p = f64::from(share) / 256.0;
            let spread = (f64::from(words) * p * (1.0 - p)).sqrt();
            for (at, &set) in set.iter().enumerate() {
                assert!(
                    (f64::from(set) - f64::from(words) * p).abs() <= 5.0 * spread,
                    "share {share}, coin {at}: set {set} times in {words}"
                );
            }
            let pairs = 63.0 * f64::from(words);
            let spread = (pairs * p * p * (1.0 - p * p)).sqrt();
            assert!(
                (f64::from(both) - pairs * p * p).abs() <= 5.0 * spread,
                "share {share}: two coins side by side are both set {both} times"
            );
        }
    }

    #[test]
    fn a_picking_leaves_room_and_has_a_power_of_two_of_boxes() {
        let pieces = Pieces::USUAL;
        for (members, wanted) in [
            (4_000_000, 1_020_000),
            (4_000_000, 4_000_000),
            (4_000_000, 3_999_000),
            (1_000_000, 10),
            (20_000, 5_000),
            (300, 150),
            (2, 2),
        ] {
            let picking = Picking::of(members, wanted, pieces);
            assert!((1..=256).contains(&picking.share));
            assert!(picking.boxes.is_power_of_two() && picking.boxes <= MOST_BOXES);
            assert_eq!(picking.blocks, members.div_ceil(pieces.block));
            // What is picked on average is what is wanted and six of its
            // spreads more, or every member.
            let picked = members as f64 * f64::from(picking.share) / 256.0;
            let spread = (wanted as f64).sqrt();
            assert!(
                picking.share == 256 || picked >= wanted as f64 + 6.0 * spread,
                "{wanted} of {members}: {picked} picked on average"
            );
            // And not far more: a part of 256 of the members at the most.
            assert!(picked <= wanted as f64 + 6.0 * spread + 16.0 + members as f64 / 256.0 + 1.0);
        }
        // With nothing to spare the picked are about what is wanted.
        let bare = Pieces {
            spare: 0.0,
            ..pieces
        };
        let picking = Picking::of(1 << 20, 1 << 19, bare);
        assert_eq!(picking.share, 129);
    }

    #[test]
    fn the_pairs_of_a_round_are_sorted_by_their_groups() {
        // The draws of a third round: l is 0, 1 or 2, and the other
        // particle of the pair is of the group 2 - l.
        let mut plan = Plan::new(3);
        plan.counts = vec![0, 10, 4, 6];
        plan.draws[2] = vec![0, 1, 1, 0];
        plan.draws[3] = vec![2, 1, 0, 0, 1, 2];
        // Round 1 takes 20 out of group 0. Round 2: four pairs of a 0 and
        // a 1. Round 3: four pairs of a 0 and a 2, and two of two 1s.
        plan.demand = vec![20 + 4 + 4, 4 + 4, 4, 0];
        let mut rounds = vec![Vec::new(); 4];
        lay_out_the_rounds(&plan, 3, &mut rounds);

        assert_eq!(
            rounds[1],
            [Kind {
                low: 0,
                high: 0,
                from_low: 0,
                from_high: 0,
                pairs: 10,
                first: 0
            }]
        );
        assert_eq!(rounds[1][0].places(3), [(0, 6), (0, 7)]);
        assert_eq!(
            rounds[2],
            [Kind {
                low: 0,
                high: 1,
                from_low: 20,
                from_high: 0,
                pairs: 4,
                first: 0
            }]
        );
        assert_eq!(rounds[2][0].places(3), [(0, 23), (1, 3)]);
        assert_eq!(
            rounds[3],
            [
                Kind {
                    low: 0,
                    high: 2,
                    from_low: 24,
                    from_high: 0,
                    pairs: 4,
                    first: 0
                },
                Kind {
                    low: 1,
                    high: 1,
                    from_low: 4,
                    from_high: 4,
                    pairs: 2,
                    first: 4
                }
            ]
        );
        assert_eq!(rounds[3][1].places(1), [(1, 6), (1, 7)]);
    }

    #[test]
    fn two_families_share_a_member_or_do_not() {
        assert!(share_a_member(&[1, 4, 9], &[2, 4]));
        assert!(share_a_member(&[7], &[7]));
        assert!(!share_a_member(&[1, 4, 9], &[2, 3, 5, 10]));
        assert!(!share_a_member(&[], &[1]));
    }
}
