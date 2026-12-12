//! The rounds: the collision step of H-DSMC in one cell, Section 2.8 and
//! Fig. 6 of the article.
//!
//! Every particle starts the step in group 0. The collisions are made in
//! rounds `k = 1` to `m`, and round `k` makes the group `f_k`: each of its
//! collisions draws `l` from `0, ..., k - 1`, each as likely, takes a
//! particle out of group `l` and one out of group `k - 1 - l`, lets them
//! collide, and puts both into group `k`, Eq. (15). A pair that the
//! acceptance test turns down is a dummy collision: its particles keep their
//! velocities and join group `k` all the same. The groups last one step.
//!
//! # How many collisions a round makes
//!
//! The step is to leave `N a_k` particles in group `k`. Eq. (29) of the
//! article gives the collisions of each round for that, taking every round
//! to draw on the groups below it as it does on average. In one step of one
//! cell the draws are not the average, and where a group holds few
//! particles, or is to be left empty (as group `m - 1` is at the longest
//! step of the order `m`), a round then asks for particles that are not
//! there, or leaves some that should be gone. Four things are done here to
//! mend that. None of them is in the article, and with many particles in
//! every group none of them changes the step.
//!
//! 1. **The draws are made before the collisions**, from the last round
//!    down. A round then makes what its group is to be left with and what
//!    the rounds above it will take: `2 N_ck` is the two together.
//! 2. **What a group is owed is carried to the next step.** A group holds a
//!    whole number of particles, and `N a_k` is not whole. The difference
//!    is kept with the cell, in its [`Carry`], and made up at the next
//!    step, so that over the steps the group holds `N a_k`. A cell begins
//!    owed a random part of a collision, so that its first step is right
//!    on average too.
//! 3. **An odd number is made even.** A collision puts two particles into
//!    its group, so a group asked for an odd number is left with one at
//!    the least. For a group whose share is less than a particle that is
//!    too many, and in the right part of the cases the round above makes
//!    one collision more, or one fewer, by turns, so that the number asked
//!    is even and the group can be left empty. Where the round has no such
//!    collision to leave out, or the cell no room for one more, the number
//!    is left odd.
//! 4. **Particles that have met are kept apart.** Eq. (15) takes its two
//!    partners to be independent of one another. Two particles that have
//!    met in this step are not, nor are two that have met a third, and so
//!    on. A partner is drawn among the particles of its group that have
//!    not.
//!
//! # A cell too small for its order
//!
//! All of this has its room only where the groups have particles to work
//! with. As a cell gets smaller the upper groups come to hold less than a
//! particle between them, and then, one after another: no partner is left
//! that the first particle has not met; an odd number cannot be made even;
//! the particles that a group then holds beyond its share are more than a
//! cell carries; and at last the cell holds fewer particles than the
//! collisions ask for. None of these is passed over in silence: the
//! [`Report`] of the step counts each, in `kin_paired`, `left_odd`,
//! `owed_let_go` and `collisions_not_made`.
//!
//! A cell is large enough for its order and its step where all four stay at
//! nothing, and there one step leaves what the order predicts, at the first
//! step of the cell as at any other. At the longest step of the order that
//! is so from 4 particles for the second order, 8 for the third, 36 for the
//! fourth, about 275 for the fifth and about 1500 for the sixth. Inside the
//! longest step it takes more: third order at half its longest step, 12.
//!
//! Where they are counted, but seldom, the step is out by little: fifth
//! order in 100 particles pairs two that have met once in 800 steps, and
//! is out by less than the one part in ten thousand that was looked for.
//! Where they are counted often it is out by much: second order in 3
//! particles at its longest step makes a third too many collisions. The
//! counts are to be added up over the steps of a run. One step says
//! little, and a cell too small may take hundreds of steps to its first
//! count.
//!
//! # A cell whose steps repeat
//!
//! What a cell keeps from step to step is not random. A cell whose number
//! of particles, or whose collision fraction, goes through the same few
//! values over and over can fall in step with them, and then round the
//! same way at every step of a kind. With 10 and 500 particles by turns,
//! second order at its longest step has been seen to make a tenth too few
//! collisions at each step of 10, and to make them up at the steps of 500;
//! nothing is counted. Over many cells it averages out, since each begins
//! at random. Where particles come and go as they do in a flow, there is
//! nothing to fall in step with.

use crate::gas::GasModel;
use crate::mixture::Bounds;
use crate::probabilities::{Probabilities, Series};
use crate::random::Rng;
use crate::step::{Cell, CollisionStep, Report, StepError};
use crate::vector::{Vector, add, norm, scale, sub};

/// The longest step is taken, and a rate at the bound is not counted as
/// above it, to within this share.
const ROUNDING: f64 = 1e-12;

/// How a step begins, whoever makes its collisions: with its bound, its
/// collision fraction and the draws of its rounds.
pub(crate) struct Begun {
    /// The report of the step, with what the plan of the step counted.
    pub(crate) report: Report,
    /// In a mixture, the largest bound of the cell.
    pub(crate) largest_bound: f64,
    /// Whether there are collisions to make: not in a cell of one particle,
    /// nor in a step of no length.
    pub(crate) rounds: bool,
}

/// A group is owed this many particles at most, or owes as many. In a cell
/// large enough for its order what is owed stays below this. In a cell too
/// small a group may come to hold more than its share at step after step,
/// and what it owes beyond this is let go, and reported.
const MOST_OWED: f64 = 4.0;

/// A partner that has met the first particle is drawn again this often
/// before the group is gone through for the ones that have not.
pub(crate) const DRAWS_OF_A_PARTNER: usize = 8;

/// In a mixture a pair is drawn again while its gases turn it down, this
/// many times at the most. The bounds are levelled so that half of the
/// pairs or more are kept at each draw, and the last pair drawn is taken
/// as it is, with the largest bound of the cell.
const DRAWS_OF_A_PAIR: usize = 64;

/// What a cell keeps from one step of H-DSMC to the next: for each group,
/// the part of a particle that it is owed, and where it stands in the
/// making even of odd numbers. That is three numbers for each group.
///
/// A solver holds one for each cell. A new one is empty, and the first step
/// of its cell fills it, at random. It belongs to its cell and to the table
/// of probabilities of its step: a step whose table has another number of
/// groups begins it anew, and one whose table has the same number takes it
/// as it is, so a cell that changes its table is to be given a new one.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Carry {
    /// The particles that each group is owed. Below zero, the group has
    /// held more than its share.
    owed: Vec<f64>,
    /// For each group, how far it is on the way to the next time that an
    /// odd number asked of it is made even: a part of one time.
    evenings: Vec<f64>,
    /// Whether the round above each group is to make a collision more, or
    /// one fewer, the next time that an odd number is made even.
    more_next: Vec<bool>,
}

impl Carry {
    /// The particles that each group is owed, group 0 first. Empty before
    /// the first step of the cell.
    pub fn owed(&self) -> &[f64] {
        &self.owed
    }
}

/// The collision step of H-DSMC, for a table of probabilities `P`.
///
/// Its inputs are the table (for the method of order `m`, the order) and the
/// margin of the bound. Everything else is computed, cell by cell and step
/// by step, from the cell, the gas and the time step: the bound, the
/// collision fraction, the shares of the groups and the collisions of each
/// round.
#[derive(Debug, Clone)]
pub struct HDsmc<P> {
    probabilities: P,
    bound_margin: f64,

    // What follows is kept between calls only to save the making of it.
    /// In a mixture, whether the largest bound of the cell is taken for
    /// every pair of gases.
    one_bound: bool,
    /// The bounds of the pairs of gases in the cell at hand, levelled.
    bounds: Bounds,
    /// The shares of the groups in the cell at hand.
    shares: Vec<f64>,
    /// The draws of the cell at hand.
    pub(crate) plan: Plan,
    /// The particles of each group, by their place in the cell.
    members: Vec<Vec<u32>>,
    /// Which particles of the cell at hand have met.
    families: Families,
    /// The group of each particle of the last cell, at the end of its step.
    groups: Vec<u16>,
    /// The collisions made in each round of the last cell.
    made: Vec<usize>,
}

impl HDsmc<Series> {
    /// H-DSMC of the given order, Eq. (22).
    ///
    /// # Panics
    ///
    /// If `order` is zero or above 65 535.
    pub fn of_order(order: usize) -> Self {
        Self::new(Series::new(order))
    }
}

impl<P: Probabilities> HDsmc<P> {
    /// The collision step that samples the groups with the given table of
    /// probabilities.
    ///
    /// # Panics
    ///
    /// If the highest group of the table is zero or above 65 535.
    pub fn new(probabilities: P) -> Self {
        let highest_group = probabilities.highest_group();
        assert!(
            (1..=usize::from(u16::MAX)).contains(&highest_group),
            "the highest group must be between 1 and 65 535"
        );
        Self {
            probabilities,
            bound_margin: 1.0,
            one_bound: false,
            bounds: Bounds::default(),
            shares: vec![0.0; highest_group + 1],
            plan: Plan::new(highest_group),
            members: vec![Vec::new(); highest_group + 1],
            families: Families::default(),
            groups: Vec::new(),
            made: vec![0; highest_group],
        }
    }

    /// Multiplies the bound that the gas model gives by `margin`, which is 1
    /// unless set here.
    ///
    /// The bound is set from the particles as the step finds them, and a
    /// collision can leave a particle faster than any of them was. A margin
    /// above 1 guards against that, at a price: the collision fraction grows
    /// with the bound, and more of the collisions are dummies.
    /// [`Report::above_the_bound`] counts the pairs that a margin would have
    /// caught.
    ///
    /// # Panics
    ///
    /// If `margin` is below 1 or not finite.
    pub fn with_bound_margin(mut self, margin: f64) -> Self {
        assert!(
            margin >= 1.0 && margin.is_finite(),
            "the margin of the bound must be at least 1"
        );
        self.bound_margin = margin;
        self
    }

    /// The table of probabilities of this step.
    pub fn probabilities(&self) -> &P {
        &self.probabilities
    }

    /// In a mixture, takes the largest bound of the cell for every pair
    /// of gases, where each pair has its own bound otherwise
    /// ([`crate::mixture`]). The gas is the same either way; with one
    /// bound the step has more dummy collisions.
    pub fn with_one_bound(mut self, one_bound: bool) -> Self {
        self.one_bound = one_bound;
        self
    }

    /// The bounds of the pairs of gases in the last cell of a mixture, as
    /// they were levelled.
    pub fn bounds(&self) -> &Bounds {
        &self.bounds
    }

    /// The margin of the bound.
    pub fn bound_margin(&self) -> f64 {
        self.bound_margin
    }

    /// The group of each particle of the last cell at the end of its step,
    /// in the order of the cell.
    pub fn groups(&self) -> &[u16] {
        &self.groups
    }

    /// The collisions made in each round of the last cell. Round `k` is at
    /// index `k - 1`.
    pub fn collisions_per_round(&self) -> &[usize] {
        &self.made
    }
}

impl<P: Probabilities> CollisionStep for HDsmc<P> {
    type Memory = Carry;

    fn collide<G: GasModel + ?Sized>(
        &mut self,
        cell: Cell<'_>,
        memory: &mut Carry,
        time_step: f64,
        gas: &G,
        rng: &mut Rng,
    ) -> Result<Report, StepError> {
        let Cell {
            velocities,
            number_density,
            gases,
        } = cell;
        let particles = velocities.len();
        assert!(
            u32::try_from(particles).is_ok(),
            "a cell holds 2^32 - 1 particles at most"
        );
        let highest_group = self.probabilities.highest_group();
        // A mixture: the particles carry the names of their gases, and
        // each pair of gases has its own bound.
        let mixture = gas.gases() > 1;
        assert!(
            if mixture {
                gases.len() == particles
            } else {
                gases.is_empty()
            },
            "a mixture has one gas for each particle, and one gas has none"
        );

        // Every particle starts the step in group 0.
        self.groups.clear();
        self.groups.resize(particles, 0);
        self.made.fill(0);

        let Begun {
            mut report,
            largest_bound,
            rounds,
        } = self.begin(
            velocities,
            number_density,
            gases,
            memory,
            time_step,
            gas,
            rng,
        )?;
        if !rounds {
            return Ok(report);
        }
        let bound = report.bound;

        for members in &mut self.members {
            members.clear();
        }
        self.members[0].extend(0..particles as u32);
        // The particles of the last round are not taken again, so with one
        // round there is no one to keep apart.
        let keep_apart = highest_group > 1;
        if keep_apart {
            self.families.begin(particles);
        }

        for round in 1..=highest_group {
            let mut made = 0;
            for at in 0..self.plan.counts[round] {
                let l = self.plan.l(round, at);
                let other = round - 1 - l;
                let enough = if l == other {
                    self.members[l].len() >= 2
                } else {
                    !self.members[l].is_empty() && !self.members[other].is_empty()
                };
                debug_assert!(enough, "the plan asks no group for more than it holds");
                if !enough {
                    report.collisions_not_made += 1;
                    continue;
                }

                let mut draws = 0;
                let (first, second, kin) = loop {
                    let first = take_one(&mut self.members[l], rng);
                    let (second, kin) = if keep_apart {
                        take_a_stranger(&mut self.members[other], first, &self.families, rng)
                    } else {
                        (take_one(&mut self.members[other], rng), false)
                    };
                    if !mixture {
                        break (first, second, kin);
                    }
                    // A pair of two gases is kept in proportion to their
                    // bound, and drawn again if it is not.
                    draws += 1;
                    let of_the_pair = self
                        .bounds
                        .between(gases[first] as usize, gases[second] as usize);
                    if of_the_pair >= largest_bound
                        || draws > DRAWS_OF_A_PAIR
                        || rng.uniform() * largest_bound < of_the_pair
                    {
                        break (first, second, kin);
                    }
                    self.members[l].push(first as u32);
                    self.members[other].push(second as u32);
                };
                report.kin_paired += usize::from(kin);
                if mixture {
                    let of = (gases[first] as usize, gases[second] as usize);
                    // A pair that its gases kept in no draw is taken with
                    // the largest bound, as one bound has it.
                    let of_the_pair = if draws > DRAWS_OF_A_PAIR {
                        largest_bound
                    } else {
                        self.bounds.between(of.0, of.1)
                    };
                    collide_a_pair_of_two_gases(
                        velocities,
                        (first, second),
                        of,
                        of_the_pair,
                        gas,
                        rng,
                        &mut report,
                    );
                } else {
                    collide_a_pair(velocities, first, second, bound, gas, rng, &mut report);
                }
                if keep_apart && round < highest_group {
                    self.families.join(first, second);
                }

                // Both join the group of the round, whether the test held
                // for them or not.
                for particle in [first, second] {
                    self.members[round].push(particle as u32);
                    self.groups[particle] = round as u16;
                }
                made += 1;
            }
            self.made[round - 1] = made;
            report.collisions += made;
        }

        Ok(report)
    }
}

impl<P: Probabilities> HDsmc<P> {
    /// Begins a step in a cell: the bound, the collision fraction that it
    /// sets, the shares of the groups, and the draws of every round, which
    /// are left in the plan of the step.
    ///
    /// A cell that is refused is left as it was, and so is its memory.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn begin<G: GasModel + ?Sized>(
        &mut self,
        velocities: &[Vector],
        number_density: f64,
        gases: &[u8],
        memory: &mut Carry,
        time_step: f64,
        gas: &G,
        rng: &mut Rng,
    ) -> Result<Begun, StepError> {
        let mixture = gas.gases() > 1;
        // The bound, and the collision fraction that it sets.
        // In a mixture it is the rate at which a particle of any gas
        // meets others, over the number density: the bounds are levelled.
        let mut largest_bound = 0.0;
        let bound = if mixture {
            self.bounds.fill(gas, velocities, gases, self.bound_margin);
            let levelled = self.bounds.level(self.one_bound);
            largest_bound = levelled.largest;
            levelled.mean
        } else {
            self.bound_margin * gas.bound(velocities)
        };
        let collision_fraction = number_density * bound * time_step;
        if !(collision_fraction.is_finite() && collision_fraction >= 0.0) {
            return Err(StepError::NotANumber { collision_fraction });
        }
        let longest_step = self.probabilities.longest_step();
        let too_long = StepError::StepTooLong {
            collision_fraction,
            longest_step,
        };
        if collision_fraction > longest_step * (1.0 + ROUNDING) {
            return Err(too_long);
        }

        let mut report = Report {
            bound,
            collision_fraction,
            ..Report::default()
        };
        if velocities.len() < 2 || collision_fraction == 0.0 {
            return Ok(Begun {
                report,
                largest_bound,
                rounds: false,
            });
        }

        // The shares of the groups, Eq. (22). A table that gives a share
        // below zero cannot take this step.
        self.probabilities
            .fill(collision_fraction, &mut self.shares);
        if self.shares.iter().any(|&share| share < -ROUNDING) {
            return Err(too_long);
        }

        // The draws of every round, and with them its collisions.
        let planned = self.plan.make(velocities.len(), &self.shares, memory, rng);
        report.evened = planned.evened;
        report.collisions_not_made = planned.not_made;
        report.owed_let_go = planned.let_go;
        report.left_odd = planned.left_odd;
        Ok(Begun {
            report,
            largest_bound,
            rounds: true,
        })
    }
}

/// The draws of one step in one cell, made before its collisions.
#[derive(Debug, Clone)]
pub(crate) struct Plan {
    /// The collisions of each round. Round `k` is at index `k`.
    pub(crate) counts: Vec<usize>,
    /// The `l` of each collision of each round above the first. In the
    /// first round every `l` is 0.
    pub(crate) draws: Vec<Vec<u16>>,
    /// The particles that the rounds planned so far take out of each group.
    pub(crate) demand: Vec<usize>,
    /// The particles that each group is left with at the end of the step.
    left: Vec<usize>,
    /// What the cell keeps, as this step leaves it: it is kept only once
    /// the plan is one that the cell can make.
    owed: Vec<f64>,
    evenings: Vec<f64>,
    more_next: Vec<bool>,
    /// No collision is added to make a number even: the cell has proved to
    /// have no room for the plan in which one was.
    no_more: bool,
    /// A collision was added to make a number even.
    more_made: bool,
    /// The groups for which an odd number was to be made even and could
    /// not be.
    left_odd: Vec<bool>,
    /// The groups for which an odd number was made even.
    evened: Vec<bool>,
}

/// What the making of a plan did.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Planned {
    /// The times an odd number was made even.
    evened: usize,
    /// The times an odd number was to be made even and could not be.
    left_odd: usize,
    /// The collisions left out, the cell having too few particles.
    not_made: usize,
    /// The particles that the groups were owed, or owed, beyond what a
    /// cell carries.
    let_go: f64,
}

impl Plan {
    pub(crate) fn new(highest_group: usize) -> Self {
        Self {
            counts: vec![0; highest_group + 1],
            draws: vec![Vec::new(); highest_group + 1],
            demand: vec![0; highest_group + 1],
            left: vec![0; highest_group + 1],
            owed: vec![0.0; highest_group + 1],
            evenings: vec![0.0; highest_group + 1],
            more_next: vec![false; highest_group + 1],
            no_more: false,
            more_made: false,
            left_odd: vec![false; highest_group + 1],
            evened: vec![false; highest_group + 1],
        }
    }

    /// The `l` of a collision of a round.
    fn l(&self, round: usize, at: usize) -> usize {
        if round == 1 {
            0
        } else {
            usize::from(self.draws[round][at])
        }
    }

    /// Makes the draws of a step: for each round, from the last one down,
    /// its collisions and the `l` of each.
    ///
    /// Group `k` is to be left with `N a_k` particles and what it is owed.
    /// What it is left with is whole, and odd or even as the number that
    /// the rounds above take out of it, since the round puts in two at a
    /// time: the nearest such number is taken, and the difference is owed
    /// at the next step.
    fn make(
        &mut self,
        particles: usize,
        shares: &[f64],
        carry: &mut Carry,
        rng: &mut Rng,
    ) -> Planned {
        let highest_group = shares.len() - 1;
        if carry.owed.len() != highest_group + 1 {
            // The first step of the cell. It begins at a random place in
            // each of the three things that it keeps, so that this step
            // too leaves every group with its share on average.
            carry.owed.clear();
            carry.owed.push(0.0);
            carry
                .owed
                .extend((0..highest_group).map(|_| 2.0 * rng.uniform() - 1.0));
            carry.evenings.clear();
            carry.evenings.push(0.0);
            carry
                .evenings
                .extend((0..highest_group).map(|_| rng.uniform()));
            carry.more_next.clear();
            carry.more_next.push(false);
            carry
                .more_next
                .extend((0..highest_group).map(|_| rng.below(2) == 1));
        }

        // The draws of the step are made from a stream of their own, and
        // every plan of the step from the start of it: a plan made anew is
        // then the one before it but for what it could not have, and no
        // number drawn for a plan that was thrown away is drawn again for
        // the collisions.
        let start = Rng::new(rng.next_u64());
        self.no_more = false;
        // The collisions to be left out, the cell having too few particles.
        let mut too_many = 0;
        loop {
            let rng = &mut start.clone();
            self.begin(carry);
            let mut to_leave_out = too_many;
            for round in (1..=highest_group).rev() {
                let share = particles as f64 * shares[round].max(0.0);
                let mut left = if self.demand[round] % 2 == 1 && share < 1.0 {
                    // An odd number is asked of a group whose share is less
                    // than a particle. Left odd, the group holds one
                    // particle; made even, none. It is to hold its share on
                    // average, so the number is made even in `1 - share` of
                    // the cases, as evenly spread over the steps as can be.
                    self.evenings[round] += 1.0 - share;
                    let due = self.evenings[round] >= 1.0;
                    if due {
                        self.evenings[round] -= 1.0;
                    }
                    if due && self.even(round, rng) {
                        self.evened[round] = true;
                        0
                    } else {
                        if due {
                            // It could not be done, and the particle that
                            // the group now holds is one more than its due.
                            self.owed[round] -= 1.0;
                            self.left_odd[round] = true;
                        }
                        1
                    }
                } else {
                    // The whole number nearest to what is wanted, odd if
                    // the demand is odd and even if it is even.
                    let wanted = share + self.owed[round];
                    let odd = self.demand[round] % 2;
                    let twos = ((wanted - odd as f64) / 2.0).round().max(0.0) as usize;
                    let left = odd + 2 * twos;
                    self.owed[round] = wanted - left as f64;
                    left
                };
                let mut count = (self.demand[round] + left) / 2;

                if to_leave_out > 0 && count > 0 {
                    // The collisions that the cell has no room for come off
                    // the highest rounds that make any. No round above
                    // takes anything out of the group of such a round, so
                    // the group is left with all that the round makes. The
                    // collisions are not owed: a cell that cannot hold
                    // them now is not to make them later.
                    debug_assert_eq!(self.demand[round], 0);
                    let left_out = count.min(to_leave_out);
                    count -= left_out;
                    left -= 2 * left_out;
                    to_leave_out -= left_out;
                }

                self.counts[round] = count;
                self.left[round] = left;
                self.draws[round].clear();
                if round == 1 {
                    self.demand[0] += 2 * count;
                } else {
                    for _ in 0..count {
                        let l = rng.below(round as u64) as usize;
                        self.demand[l] += 1;
                        self.demand[round - 1 - l] += 1;
                        self.draws[round].push(l as u16);
                    }
                }
            }

            if self.demand[0] <= particles {
                // A plan that the cell can make: what it leaves is kept.
                debug_assert_eq!(to_leave_out, 0);
                let mut let_go = 0.0;
                for (kept, &owed) in carry.owed.iter_mut().zip(&self.owed) {
                    *kept = owed.clamp(-MOST_OWED, MOST_OWED);
                    let_go += (owed - *kept).abs();
                }
                carry.evenings.clone_from(&self.evenings);
                carry.more_next.clone_from(&self.more_next);
                return Planned {
                    evened: self.evened.iter().filter(|&&evened| evened).count(),
                    left_odd: self.left_odd.iter().filter(|&&odd| odd).count(),
                    not_made: too_many,
                    let_go,
                };
            }

            // The cell has too few particles for these collisions. If one
            // was added to make a number even, the step is planned anew
            // with none added: the number that was to be made even by it
            // is left odd, and reported. If none was, the step is planned
            // anew with one collision fewer.
            if self.more_made && !self.no_more {
                self.no_more = true;
            } else {
                too_many += 1;
            }
        }
    }

    /// Begins a plan from what the cell has kept.
    fn begin(&mut self, carry: &Carry) {
        self.owed.clone_from(&carry.owed);
        self.evenings.clone_from(&carry.evenings);
        self.more_next.clone_from(&carry.more_next);
        self.demand.fill(0);
        self.evened.fill(false);
        self.more_made = false;
        self.left_odd.fill(false);
    }

    /// Makes even the number of particles asked of a group: the round above
    /// it makes one collision more with a particle of the group, or one
    /// fewer, by turns, so that over the steps it makes as many as it
    /// would have.
    ///
    /// It is done only where the round could make either: where it has such
    /// a collision to leave out. A collision more is then made only if the
    /// cell has room for it.
    ///
    /// Returns whether it could be done.
    fn even(&mut self, group: usize, rng: &mut Rng) -> bool {
        let round = group + 1;
        // The collisions of the round that take a particle of the group
        // are the ones between it and group 0: l = 0 and l = group.
        let with_the_group = self.draws[round]
            .iter()
            .position(|&l| l == 0 || usize::from(l) == group);
        let Some(at) = with_the_group.filter(|_| self.left[round] >= 2) else {
            return false;
        };

        if self.more_next[group] {
            if self.no_more {
                return false;
            }
            let l = if rng.below(2) == 0 { 0 } else { group as u16 };
            self.draws[round].push(l);
            self.counts[round] += 1;
            self.demand[0] += 1;
            self.demand[group] += 1;
            self.left[round] += 2;
            self.more_made = true;
        } else {
            self.draws[round].swap_remove(at);
            self.counts[round] -= 1;
            self.demand[0] -= 1;
            self.demand[group] -= 1;
            self.left[round] -= 2;
        }
        self.more_next[group] = !self.more_next[group];
        true
    }
}

/// Which particles of a cell have met in the step at hand.
///
/// The family of a particle is every particle that its velocity depends on:
/// itself, the ones it has been paired with, and their families as they
/// were then. Two particles whose families share a member are not
/// independent of one another.
#[derive(Debug, Clone, Default)]
struct Families {
    /// The family of each particle. A number below the particles of the
    /// cell is the particle itself, which has met no one. Any other is a
    /// family of `kin`, counted from the number of particles.
    of: Vec<u32>,
    /// The members of every family that a pair has made, each in rising
    /// order, one family after another.
    kin: Vec<u32>,
    /// Where each of those families starts in `kin`, and where the last
    /// one ends.
    starts: Vec<usize>,
    /// A family in the making.
    joined: Vec<u32>,
}

impl Families {
    /// Begins a step: no particle has met another.
    fn begin(&mut self, particles: usize) {
        self.of.clear();
        self.of.extend(0..particles as u32);
        self.kin.clear();
        self.starts.clear();
        self.starts.push(0);
    }

    /// The family of a particle, in rising order.
    fn family(&self, particle: usize) -> &[u32] {
        match (self.of[particle] as usize).checked_sub(self.of.len()) {
            None => std::slice::from_ref(&self.of[particle]),
            Some(family) => &self.kin[self.starts[family]..self.starts[family + 1]],
        }
    }

    /// Whether the families of two particles share a member.
    fn have_met(&self, first: usize, second: usize) -> bool {
        let (first, second) = (self.family(first), self.family(second));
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

    /// Two particles are paired: the family of each is now the two
    /// families together.
    fn join(&mut self, first: usize, second: usize) {
        let mut joined = std::mem::take(&mut self.joined);
        joined.clear();
        let (a, b) = (self.family(first), self.family(second));
        let (mut i, mut j) = (0, 0);
        while i < a.len() || j < b.len() {
            let next = match (a.get(i), b.get(j)) {
                (Some(&x), Some(&y)) if x == y => {
                    i += 1;
                    j += 1;
                    x
                }
                (Some(&x), Some(&y)) if x < y => {
                    i += 1;
                    x
                }
                (Some(&x), None) => {
                    i += 1;
                    x
                }
                (_, Some(&y)) => {
                    j += 1;
                    y
                }
                (None, None) => unreachable!("one of the two has a member left"),
            };
            joined.push(next);
        }

        let family = u32::try_from(self.of.len() + self.starts.len() - 1)
            .expect("the particles and the pairs of a cell are below 2^32 together");
        self.kin.extend_from_slice(&joined);
        self.starts.push(self.kin.len());
        self.of[first] = family;
        self.of[second] = family;
        self.joined = joined;
    }
}

/// Takes a particle out of a group, each of its particles as likely.
fn take_one(group: &mut Vec<u32>, rng: &mut Rng) -> usize {
    let at = rng.below(group.len() as u64) as usize;
    group.swap_remove(at) as usize
}

/// Takes out of a group a partner for `first`: one of the particles of the
/// group that have not met it, each as likely.
///
/// If all of them have, one of them is taken all the same, and the second
/// value says so.
fn take_a_stranger(
    group: &mut Vec<u32>,
    first: usize,
    families: &Families,
    rng: &mut Rng,
) -> (usize, bool) {
    for _ in 0..DRAWS_OF_A_PARTNER {
        let at = rng.below(group.len() as u64) as usize;
        if !families.have_met(first, group[at] as usize) {
            return (group.swap_remove(at) as usize, false);
        }
    }

    // Nearly all of the group have met it: the ones that have not are
    // looked for one by one.
    let is_a_stranger = |&particle: &u32| !families.have_met(first, particle as usize);
    let strangers = group
        .iter()
        .filter(|particle| is_a_stranger(particle))
        .count();
    if strangers == 0 {
        return (take_one(group, rng), true);
    }
    let pick = rng.below(strangers as u64) as usize;
    let at = (0..group.len())
        .filter(|&at| is_a_stranger(&group[at]))
        .nth(pick)
        .expect("the pick is below the number of strangers");
    (group.swap_remove(at) as usize, false)
}

/// Lets two particles meet: the acceptance test, and the collision if it
/// holds.
///
/// The test is `α < σ_T c_r / (σ_T c_r)_max` with `α` uniform in `[0, 1)`.
/// A collision keeps the velocity of the centre of mass of the pair, and
/// the gas model gives their relative velocity after it.
fn collide_a_pair<G: GasModel + ?Sized>(
    velocities: &mut [Vector],
    first: usize,
    second: usize,
    bound: f64,
    gas: &G,
    rng: &mut Rng,
    report: &mut Report,
) {
    let met = meet(
        velocities[first],
        velocities[second],
        bound,
        gas,
        rng,
        report,
    );
    if let Some((of_first, of_second)) = met {
        velocities[first] = of_first;
        velocities[second] = of_second;
    }
}

/// What two particles of the given velocities leave their meeting with:
/// nothing if the acceptance test turns them down, which is counted in the
/// report, as a pair above the bound is.
pub(crate) fn meet<G: GasModel + ?Sized>(
    first: Vector,
    second: Vector,
    bound: f64,
    gas: &G,
    rng: &mut Rng,
    report: &mut Report,
) -> Option<(Vector, Vector)> {
    let relative = sub(first, second);
    let relative_speed = norm(relative);
    let rate = gas.collision_rate(relative_speed);

    let accepted = if rate >= bound {
        // At the bound the test always holds, and no number need be drawn.
        if rate > bound * (1.0 + ROUNDING) {
            report.above_the_bound += 1;
        }
        true
    } else {
        rng.uniform() * bound < rate
    };

    if !accepted {
        report.dummy_collisions += 1;
        return None;
    }

    let relative = gas.scatter(relative, relative_speed, rng);
    let centre = scale(add(first, second), 0.5);
    let half = scale(relative, 0.5);
    Some((add(centre, half), sub(centre, half)))
}

/// Lets a particle of one gas meet one of another, as [`collide_a_pair`]
/// does two of one gas: `of` is the gases of the two, and `bound` the
/// bound of that pair of gases. The velocity of the centre of mass is
/// kept, and each particle has the share of the relative velocity that
/// the mass of the other gives it.
fn collide_a_pair_of_two_gases<G: GasModel + ?Sized>(
    velocities: &mut [Vector],
    (first, second): (usize, usize),
    of: (usize, usize),
    bound: f64,
    gas: &G,
    rng: &mut Rng,
    report: &mut Report,
) {
    let relative = sub(velocities[first], velocities[second]);
    let relative_speed = norm(relative);
    let rate = gas.rate_between(of.0, of.1, relative_speed);

    let accepted = if rate >= bound {
        if rate > bound * (1.0 + ROUNDING) {
            report.above_the_bound += 1;
        }
        true
    } else {
        rng.uniform() * bound < rate
    };

    if !accepted {
        report.dummy_collisions += 1;
        return;
    }

    let turned = gas.scatter_between(of.0, of.1, relative, relative_speed, rng);
    // The first has the share `m_2 / (m_1 + m_2)` of the relative velocity
    // about the centre of mass, and the second the rest.
    let share = gas.share_between(of.0, of.1);
    let centre = add(
        scale(velocities[first], 1.0 - share),
        scale(velocities[second], share),
    );
    velocities[first] = add(centre, scale(turned, share));
    velocities[second] = sub(centre, scale(turned, 1.0 - share));
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_particle_is_taken_out_of_its_group_each_as_likely() {
        let mut rng = Rng::new(4);
        let mut seen = [0_u32; 5];
        for _ in 0..50_000 {
            let mut group = vec![0, 1, 2, 3, 4];
            let taken = take_one(&mut group, &mut rng);
            assert_eq!(group.len(), 4);
            assert!(!group.contains(&(taken as u32)));
            seen[taken] += 1;
        }
        for count in seen {
            assert!((f64::from(count) - 1e4).abs() < 5.0 * 8000.0_f64.sqrt());
        }
    }

    #[test]
    fn particles_have_met_when_one_depends_on_the_other() {
        let mut families = Families::default();
        families.begin(6);
        for first in 0..6 {
            for second in 0..6 {
                assert_eq!(families.have_met(first, second), first == second);
            }
        }

        // 0 meets 1, and then 1 meets 2.
        families.join(0, 1);
        assert_eq!(families.family(0), [0, 1]);
        assert_eq!(families.family(1), [0, 1]);
        families.join(2, 1);
        assert_eq!(families.family(1), [0, 1, 2]);
        assert_eq!(families.family(2), [0, 1, 2]);
        // 0 has not changed since it met 1.
        assert_eq!(families.family(0), [0, 1]);

        assert!(families.have_met(0, 1));
        assert!(families.have_met(1, 2));
        // The velocity of 2 depends on what 1 was, and so on 0.
        assert!(families.have_met(0, 2));
        assert!(families.have_met(2, 0));
        for stranger in 3..6 {
            for known in 0..3 {
                assert!(!families.have_met(known, stranger));
            }
        }

        // 3 meets 4. Then 4 meets 2, which leaves 3 and 0 as they were:
        // those two still have nothing in common.
        families.join(4, 3);
        families.join(4, 2);
        assert_eq!(families.family(4), [0, 1, 2, 3, 4]);
        assert_eq!(families.family(3), [3, 4]);
        assert!(!families.have_met(3, 0));
        assert!(!families.have_met(3, 1));
        assert!(families.have_met(3, 2));
        assert!(!families.have_met(5, 4));

        // A step begins with no one having met.
        families.begin(6);
        assert!(!families.have_met(0, 1));
        assert_eq!(families.family(4), [4]);
    }

    #[test]
    fn a_partner_is_one_of_those_that_have_not_met_the_first_each_as_likely() {
        let mut families = Families::default();
        families.begin(8);
        families.join(0, 1);
        families.join(0, 2);
        // 0 has met 1 and 2, and 3 to 7 are strangers to it.
        let mut rng = Rng::new(5);
        let mut seen = [0_u32; 8];
        for _ in 0..50_000 {
            let mut group = vec![1, 2, 3, 4, 5, 6, 7];
            let (partner, kin) = take_a_stranger(&mut group, 0, &families, &mut rng);
            assert!(!kin);
            assert_eq!(group.len(), 6);
            assert!(!group.contains(&(partner as u32)));
            seen[partner] += 1;
        }
        assert_eq!(seen[..3], [0, 0, 0]);
        for &count in &seen[3..] {
            assert!((f64::from(count) - 1e4).abs() < 5.0 * 8000.0_f64.sqrt());
        }

        // Two strangers among many that have met it are found, each as
        // often as the other: nearly always by going through the group.
        families.begin(40);
        for other in 1..38 {
            families.join(0, other);
        }
        let mut seen = [0_u32; 2];
        for _ in 0..20_000 {
            let mut group: Vec<u32> = (1..40).collect();
            let (partner, kin) = take_a_stranger(&mut group, 0, &families, &mut rng);
            assert!(!kin && (partner == 38 || partner == 39));
            assert_eq!(group.len(), 38);
            seen[partner - 38] += 1;
        }
        assert!((f64::from(seen[0]) - 1e4).abs() < 5.0 * 5000.0_f64.sqrt());

        // With no stranger left, one that has met it is taken, and said to
        // be.
        let mut group = vec![1, 2];
        let (partner, kin) = take_a_stranger(&mut group, 0, &families, &mut rng);
        assert!(kin && (partner == 1 || partner == 2));
        assert_eq!(group.len(), 1);
    }

    /// What the plans of a run reported, summed.
    #[derive(Debug, Default, Clone, Copy, PartialEq)]
    struct Reported {
        left_odd: usize,
        not_made: usize,
        let_go: f64,
    }

    impl Reported {
        fn add(&mut self, planned: Planned) {
            self.left_odd += planned.left_odd;
            self.not_made += planned.not_made;
            self.let_go += planned.let_go;
        }

        fn nothing(&self) -> bool {
            *self == Self::default()
        }
    }

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() < 1e-9
    }

    /// What a step has left in the carry of its cell is what its plan says,
    /// group by group, whatever was planned and thrown away on the way.
    fn check_what_is_kept(
        plan: &Plan,
        planned: Planned,
        shares: &[f64],
        particles: usize,
        before: &Carry,
        after: &Carry,
    ) {
        let said = format!(
            "shares {shares:?}, {particles} particles: {planned:?}, left {:?}, demand {:?}, \
             before {before:?}, after {after:?}",
            plan.left, plan.demand
        );
        let mut left_out = 0.0;
        let mut to_let_go = 0.0;
        let mut at_the_limit = false;
        for group in 1..shares.len() {
            let share = particles as f64 * shares[group].max(0.0);
            let (evened, odd) = (plan.evened[group], plan.left_odd[group]);
            assert!(!(evened && odd), "{said}");
            // The collision more, or fewer, that made even the number of
            // the group below is two particles that this group is not
            // owed, and does not owe: without them it is left with the
            // number that its share was rounded to.
            let rounded = plan.left[group] as f64
                - match (plan.evened[group - 1], before.more_next[group - 1]) {
                    (false, _) => 0.0,
                    (true, true) => 2.0,
                    (true, false) => -2.0,
                };
            // An odd number was asked of a group with less than a particle
            // for its share.
            let by_turns = share < 1.0 && (evened || plan.demand[group] % 2 == 1);
            let owed = if by_turns {
                let due = evened || odd;
                assert_eq!(plan.left[group], usize::from(!evened), "{said}");
                let evenings = before.evenings[group] + 1.0 - share - f64::from(u8::from(due));
                assert!(close(after.evenings[group], evenings), "{said}");
                assert!((0.0..1.0 + 1e-9).contains(&after.evenings[group]), "{said}");
                assert_eq!(
                    after.more_next[group],
                    before.more_next[group] ^ evened,
                    "{said}"
                );
                before.owed[group] - f64::from(u8::from(odd))
            } else {
                assert!(!evened && !odd, "{said}");
                assert_eq!(after.evenings[group], before.evenings[group], "{said}");
                assert_eq!(after.more_next[group], before.more_next[group], "{said}");
                share + before.owed[group] - rounded
            };

            // The limit of what a cell carries is 4 particles.
            assert!(after.owed[group].abs() <= 4.0, "{said}");
            if planned.not_made == 0 {
                assert!(close(after.owed[group], owed.clamp(-4.0, 4.0)), "{said}");
                to_let_go += (owed - after.owed[group]).abs();
                if !by_turns {
                    // The nearest number of its parity is within one, but
                    // where that would be below nothing.
                    assert!(owed <= 1.0 + 1e-9, "{said}");
                    assert!(owed >= -1.0 - 1e-9 || rounded <= 1.0, "{said}");
                }
            } else if after.owed[group].abs() == 4.0 {
                at_the_limit = true;
            } else {
                // A collision left out is two particles that the group is
                // not owed.
                let twos = (owed - after.owed[group]) / 2.0;
                assert!(close(twos, twos.round()) && twos > -1e-9, "{said}");
                assert!(twos.round() == 0.0 || !by_turns, "{said}");
                left_out += twos.round();
            }
        }
        if planned.not_made == 0 {
            assert!(close(planned.let_go, to_let_go), "{said}");
        } else if !at_the_limit {
            assert_eq!(left_out, planned.not_made as f64, "{said}");
            assert_eq!(planned.let_go, 0.0, "{said}");
        }
    }

    /// The plans of many steps of one cell, each checked for what the
    /// collisions will rely on and for what it leaves in the cell.
    fn check_the_plans(shares: &[f64], particles: usize, steps: usize, seed: u64) -> Reported {
        let highest = shares.len() - 1;
        let mut rng = Rng::new(seed);
        let mut plan = Plan::new(highest);
        let mut carry = Carry::default();
        let mut left = vec![0.0; highest + 1];
        let mut reported = Reported::default();
        for step in 0..steps {
            let before = carry.clone();
            let planned = plan.make(particles, shares, &mut carry, &mut rng);
            reported.add(planned);

            // What the rounds take out of each group, counted again.
            let mut demand = vec![0; highest + 1];
            demand[0] = 2 * plan.counts[1];
            for round in 2..=highest {
                assert_eq!(plan.draws[round].len(), plan.counts[round]);
                for at in 0..plan.counts[round] {
                    let l = plan.l(round, at);
                    assert!(l < round);
                    demand[l] += 1;
                    demand[round - 1 - l] += 1;
                }
            }
            assert_eq!(demand, plan.demand);

            // No group is asked for more than it holds.
            assert!(demand[0] <= particles);
            for round in 1..=highest {
                assert_eq!(2 * plan.counts[round], demand[round] + plan.left[round]);
                left[round] += plan.left[round] as f64;
            }

            assert_eq!(carry.owed.len(), highest + 1);
            if step > 0 {
                check_what_is_kept(&plan, planned, shares, particles, &before, &carry);
            }
        }

        // Where every collision could be made and nothing owed was let go,
        // a group has been left with its share over the steps, to within
        // what it owes at the ends.
        if reported.not_made == 0 && reported.let_go == 0.0 {
            for round in 1..=highest {
                let due = steps as f64 * particles as f64 * shares[round].max(0.0);
                assert!(
                    (left[round] - due).abs() <= 2.0 * MOST_OWED + 1e-6,
                    "shares {shares:?}, {particles} particles, group {round}: {} left, {due} due",
                    left[round]
                );
            }
        }
        reported
    }

    /// Tables of shares that are not of the article's making: some have a
    /// group with next to nothing below a group with plenty.
    const OTHER_SHARES: [&[f64]; 5] = [
        &[0.6, 0.2, 0.002, 0.098, 0.1],
        &[0.5, 0.01, 0.3, 0.19],
        &[0.4, 0.3, 0.2, 0.1],
        &[0.7, 0.0, 0.0, 0.3],
        &[0.25, 0.25, 0.0, 0.25, 0.25],
    ];

    #[test]
    fn a_plan_asks_no_group_for_more_than_it_holds() {
        let mut seed = 0;
        let mut too_small = 0;
        for order in 1..=6 {
            let series = Series::new(order);
            for part in [0.05, 0.3, 0.7, 0.97, 1.0] {
                let shares = series.shares(part * series.longest_step());
                for particles in [2, 3, 4, 5, 7, 10, 20, 50, 333, 5000] {
                    seed += 1;
                    let steps = if particles > 1000 { 50 } else { 2000 };
                    let reported = check_the_plans(&shares, particles, steps, seed);
                    too_small += usize::from(!reported.nothing());
                    // In a cell of thousands there is nothing to report,
                    // nor with one round, but where more particles are to
                    // collide than can find partners.
                    assert!(
                        reported.nothing()
                            || (order > 1 && particles < 1000)
                            || (order == 1
                                && particles as f64 * shares[1] > (2 * (particles / 2)) as f64),
                        "order {order}, {part} of the longest step, {particles} particles: \
                         {reported:?}"
                    );
                }
            }
        }
        // The cells too small for their orders are among these, with their
        // collisions left out and what they owe let go.
        assert!(too_small > 50);

        for shares in OTHER_SHARES {
            for particles in [2, 3, 5, 8, 20, 50, 333, 5000] {
                seed += 1;
                check_the_plans(shares, particles, 2000, seed);
            }
        }
    }

    #[test]
    fn a_collision_that_the_cell_has_no_room_for_is_left_out_of_the_highest_round() {
        // Second order at its longest step asks a cell of two particles
        // for a collision of each round at some of its steps, which takes
        // three. The one of the second round is left out, and the first
        // round then makes none either, its group being due no particle.
        let shares = Series::new(2).shares(2.0 / 3.0);
        let mut rng = Rng::new(8);
        let mut plan = Plan::new(2);
        let mut carry = Carry::default();
        let mut not_made = 0;
        for _ in 0..1000 {
            let planned = plan.make(2, &shares, &mut carry, &mut rng);
            assert_eq!(plan.counts[2], 0);
            assert!(planned.not_made <= 1);
            not_made += planned.not_made;
        }
        assert!(not_made > 100);

        // Third order in two particles: the second round takes three, and
        // makes none. The third can make one, of the two particles that
        // the first round has put into group 1.
        let shares = Series::new(3).shares(0.5);
        let mut plan = Plan::new(3);
        let mut carry = Carry::default();
        let (mut not_made, mut made) = (0, [0; 4]);
        for _ in 0..1000 {
            let planned = plan.make(2, &shares, &mut carry, &mut rng);
            assert_eq!(plan.counts[2], 0);
            assert!(plan.counts[1] <= 1 && plan.counts[3] <= plan.counts[1]);
            not_made += planned.not_made;
            for round in 1..=3 {
                made[round] += plan.counts[round];
            }
        }
        assert!(not_made > 10);
        assert!(made[1] > 10 && made[3] > 10, "{made:?}, {not_made}");
    }

    #[test]
    fn a_number_is_made_even_by_one_collision_more_and_one_fewer_by_turns() {
        // Third order at its longest step: group 2 is to be left empty, at
        // the first step of the cell as at any other.
        let shares = Series::new(3).shares(0.5);
        let mut rng = Rng::new(6);
        let mut plan = Plan::new(3);
        let mut carry = Carry::default();
        let mut evened = 0;
        for _ in 0..1000 {
            let before = carry.more_next.get(2).copied();
            let planned = plan.make(1000, &shares, &mut carry, &mut rng);
            assert_eq!(plan.left[2], 0);
            assert_eq!(planned.let_go, 0.0);
            assert!(carry.owed[3].abs() <= 1.0);
            evened += planned.evened;
            if let Some(before) = before {
                assert_eq!(carry.more_next[2], before ^ (planned.evened == 1));
            }
        }
        assert!((400..600).contains(&evened));
    }

    /// Many new cells, each taken through its first steps. Returns what
    /// their plans reported, and for each of the steps how far the mean of
    /// what each group is left with is from its share, and the mean of the
    /// collisions of each round from Eq. (29), in standard errors.
    fn the_first_steps(
        shares: &[f64],
        particles: usize,
        steps: usize,
        cells: usize,
        seed: u64,
    ) -> (Reported, Vec<Vec<f64>>) {
        let highest = shares.len() - 1;
        let counts =
            crate::counts::collisions_per_round(particles, shares).expect("no share is below zero");
        let mut rng = Rng::new(seed);
        let mut plan = Plan::new(highest);
        let mut reported = Reported::default();
        // For each step, each group and then each round: the sum and the
        // sum of squares.
        let mut sums = vec![vec![(0.0, 0.0); 2 * highest]; steps];
        for _ in 0..cells {
            let mut carry = Carry::default();
            for sums in &mut sums {
                reported.add(plan.make(particles, shares, &mut carry, &mut rng));
                let values = plan.left[1..].iter().chain(&plan.counts[1..]);
                for (sum, &value) in sums.iter_mut().zip(values) {
                    sum.0 += value as f64;
                    sum.1 += (value * value) as f64;
                }
            }
        }
        let n = cells as f64;
        let off = sums
            .iter()
            .map(|sums| {
                (0..2 * highest)
                    .map(|at| {
                        let expected = if at < highest {
                            particles as f64 * shares[at + 1].max(0.0)
                        } else {
                            counts[at - highest]
                        };
                        let mean = sums[at].0 / n;
                        // A number that never varies is right or wrong
                        // outright: the noise is taken to be one in all the
                        // cells at the least.
                        let variance = (sums[at].1 / n - mean * mean).max(1.0 / n);
                        (mean - expected) / (variance / n).sqrt()
                    })
                    .collect()
            })
            .collect();
        (reported, off)
    }

    fn the_farthest_off(off: &[Vec<f64>]) -> f64 {
        off.iter().flatten().fold(0.0, |most, z| most.max(z.abs()))
    }

    #[test]
    fn the_first_steps_of_a_new_cell_leave_each_group_its_share_on_average() {
        for (order, part, particles) in [
            (2, 1.0, 10),
            (2, 0.3, 20),
            (3, 1.0, 10),
            (3, 1.0, 20),
            (3, 0.6, 20),
            (3, 1.0, 300),
            (4, 1.0, 20),
            (4, 0.97, 50),
            (5, 1.0, 100),
        ] {
            let series = Series::new(order);
            let shares = series.shares(part * series.longest_step());
            let seed = (100 * order + particles) as u64;
            let (reported, off) = the_first_steps(&shares, particles, 4, 400_000, seed);
            eprintln!(
                "order {order}, {part} of the longest step, {particles} particles: {off:.1?}"
            );
            assert!(reported.nothing());
            assert!(the_farthest_off(&off) < 4.5);
        }
    }

    #[test]
    fn a_cell_that_reports_nothing_is_right_from_its_first_step() {
        // Cells of a few particles, and tables that are not the article's.
        // Many of these are too small for what is asked of them, and say
        // so. The others leave each group its share and make the
        // collisions of Eq. (29) in each round, at each of their first
        // steps.
        let mut tables: Vec<(String, Vec<f64>, usize)> = Vec::new();
        for order in 2..=4 {
            let series = Series::new(order);
            for part in [0.1, 0.5, 0.99, 1.0] {
                let shares = series.shares(part * series.longest_step());
                for particles in [2, 3, 4, 5, 6, 8, 12] {
                    let name = format!("order {order}, {part} of the longest step");
                    tables.push((name, shares.clone(), particles));
                }
            }
        }
        for shares in OTHER_SHARES {
            for particles in [3, 8, 20, 50, 200] {
                tables.push((format!("{shares:?}"), shares.to_vec(), particles));
            }
        }

        let mut said_nothing = Vec::new();
        for (seed, (name, shares, particles)) in tables.iter().enumerate() {
            let (reported, off) = the_first_steps(shares, *particles, 3, 100_000, seed as u64);
            if reported.nothing() {
                let farthest = the_farthest_off(&off);
                assert!(
                    farthest < 5.0,
                    "{name}, {particles} particles: {farthest:.1} standard errors off, {off:.1?}"
                );
                said_nothing.push((name.as_str(), *particles));
            }
        }

        let silent = |name: &str, particles: usize| said_nothing.contains(&(name, particles));
        // Second order has room in 4 particles, and none in 2 or 3.
        for part in ["0.1", "0.5", "1"] {
            let name = format!("order 2, {part} of the longest step");
            assert!(!silent(&name, 2) && !silent(&name, 3));
            assert!(silent(&name, 4) && silent(&name, 6) && silent(&name, 12));
        }
        assert!(silent("order 3, 1 of the longest step", 8));
        assert!(!silent("order 3, 1 of the longest step", 6));
        assert!(silent("order 4, 1 of the longest step", 12));
        assert!(!silent("order 4, 1 of the longest step", 8));
        // A group with next to nothing below one with plenty: 20 particles
        // are too few, since the round between seldom has a collision to
        // leave out.
        let name = format!("{:?}", OTHER_SHARES[0]);
        assert!(!silent(&name, 20) && !silent(&name, 50));
        let name = format!("{:?}", OTHER_SHARES[2]);
        assert!(silent(&name, 20) && silent(&name, 200));
        assert!(said_nothing.len() >= 30, "{}", said_nothing.len());
    }
}
