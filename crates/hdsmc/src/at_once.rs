//! What it takes to do the work of one step on several processors at
//! once: threads that share out pieces of work between them, [`Hands`],
//! and the velocities of a cell as several threads hold them, [`Apart`].
//!
//! The collision step that uses them is [`crate::side_by_side`]. They are
//! open to a scheme that is not of this crate, so that it can be timed on
//! the same footing.
//!
//! The one `unsafe` code of the solver is here, in [`Apart`]: a collision
//! writes two velocities, and two threads that make collisions at once
//! write to the same cell. It is sound for as long as no particle is in
//! two of the pairs that are made at once, which is for the scheme to see
//! to.

use std::marker::PhantomData;
use std::sync::Mutex;
use std::sync::atomic::Ordering::{Relaxed, SeqCst};
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize};

use crate::random::Rng;
use crate::vector::Vector;

/// A thread that waits for work turns in place this many times, and then
/// lets the machine have its processor between one look and the next.
const TURNS_BEFORE_A_REST: u32 = 1 << 14;

/// Threads that share out pieces of work: the one that leads, which hands
/// out a piece of work and takes parts of it too, and the others, which
/// take the parts that they find untaken.
///
/// A piece of work is a plain value `W` and a number of parts. Which
/// thread takes which part is not fixed, so the work of a part must not
/// depend on it.
#[derive(Debug)]
pub struct Hands<W> {
    /// The threads besides the one that leads.
    others: usize,
    /// The work at hand, and the parts that it is in. No work: the threads
    /// are sent home.
    work: Mutex<(Option<W>, usize)>,
    /// Counts the pieces of work handed out: a thread that sees it move
    /// takes up the new work.
    call: AtomicU64,
    /// The next part of the work that no thread has taken.
    next: AtomicUsize,
    /// The others that are through with the work at hand.
    through: AtomicUsize,
    /// A thread has panicked.
    failed: AtomicBool,
}

impl<W: Copy + Send> Hands<W> {
    /// The hands of `processors` threads: the one that leads and the
    /// others.
    ///
    /// # Panics
    ///
    /// If `processors` is zero.
    pub fn new(processors: usize) -> Self {
        assert!(
            processors > 0,
            "the work is done by one thread at the least"
        );
        Self {
            others: processors - 1,
            work: Mutex::new((None, 0)),
            call: AtomicU64::new(0),
            next: AtomicUsize::new(0),
            through: AtomicUsize::new(0),
            failed: AtomicBool::new(false),
        }
    }

    /// Starts the other threads, each of which does `follow`, does `lead`
    /// on this thread, and sends the others home when it is done, also if
    /// it is done by a panic. `follow` is to call [`Hands::follow`], and
    /// `lead` hands out the work with [`Hands::all`].
    ///
    /// With one processor no thread is started.
    pub fn at_work<R>(&self, follow: impl Fn() + Sync, lead: impl FnOnce() -> R) -> R {
        if self.others == 0 {
            return lead();
        }
        std::thread::scope(|scope| {
            for _ in 0..self.others {
                scope.spawn(&follow);
            }
            let _home = SendHome(self);
            lead()
        })
    }

    /// Hands a piece of work to every thread, takes parts of it too, and
    /// comes back when all of it is done. `part` does one part on this
    /// thread.
    ///
    /// Work of one part is done by this thread alone.
    ///
    /// # Panics
    ///
    /// If another thread has panicked.
    pub fn all(&self, work: W, parts: usize, mut part: impl FnMut(usize)) {
        if self.others == 0 || parts < 2 {
            for at in 0..parts {
                part(at);
            }
            return;
        }
        *self.work.lock().expect("a thread failed") = (Some(work), parts);
        self.next.store(0, SeqCst);
        self.through.store(0, SeqCst);
        self.call.fetch_add(1, SeqCst);
        self.take_parts(parts, &mut part);
        let mut turns = 0;
        while self.through.load(SeqCst) < self.others {
            assert!(!self.failed.load(SeqCst), "a thread of the step failed");
            wait(&mut turns);
        }
    }

    /// What a thread other than the leading one does: the parts of each
    /// piece of work that it finds untaken, until it is sent home. `part`
    /// does one part of a piece of work.
    pub fn follow(&self, mut part: impl FnMut(W, usize)) {
        let _said = SayIfFailed(&self.failed);
        let mut heard = 0;
        loop {
            let mut turns = 0;
            while self.call.load(SeqCst) == heard {
                wait(&mut turns);
            }
            heard += 1;
            let (work, parts) = *self.work.lock().unwrap_or_else(|held| held.into_inner());
            let Some(work) = work else {
                return;
            };
            self.take_parts(parts, &mut |at| part(work, at));
            self.through.fetch_add(1, SeqCst);
        }
    }

    fn take_parts(&self, parts: usize, part: &mut impl FnMut(usize)) {
        loop {
            let at = self.next.fetch_add(1, Relaxed);
            if at >= parts {
                return;
            }
            part(at);
        }
    }
}

/// Sends the other threads home when it goes, however it goes.
struct SendHome<'a, W>(&'a Hands<W>);

impl<W> Drop for SendHome<'_, W> {
    fn drop(&mut self) {
        let hands = self.0;
        *hands.work.lock().unwrap_or_else(|held| held.into_inner()) = (None, 0);
        hands.call.fetch_add(1, SeqCst);
    }
}

/// Says that its thread has failed, if it goes by a panic.
struct SayIfFailed<'a>(&'a AtomicBool);

impl Drop for SayIfFailed<'_> {
    fn drop(&mut self) {
        if std::thread::panicking() {
            self.0.store(true, SeqCst);
        }
    }
}

/// Turns in place once more, and after many turns lets the machine have
/// the processor for a moment.
fn wait(turns: &mut u32) {
    if *turns < TURNS_BEFORE_A_REST {
        *turns += 1;
        std::hint::spin_loop();
    } else {
        std::thread::yield_now();
    }
}

/// The random numbers of one part of a piece of work: set by the key of
/// the work and the place of the part, whichever thread takes it.
pub fn stream_of(key: u64, part: usize) -> Rng {
    Rng::new(key ^ (part as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15))
}

/// The velocities of a cell, handed to several threads at once, each of
/// which reads and writes the particles of its own pairs and no others.
#[derive(Debug)]
pub struct Apart<'a> {
    first: *mut Vector,
    len: usize,
    /// The cell is held for as long as this is.
    held: PhantomData<&'a mut [Vector]>,
}

// SAFETY: the velocities are plain numbers, and the one way to them is
// through `get` and `set`, whose callers see to it that no particle is
// read or written by two threads at once.
unsafe impl Send for Apart<'_> {}
// SAFETY: as above.
unsafe impl Sync for Apart<'_> {}

impl<'a> Apart<'a> {
    /// The velocities of a cell, held until this is let go.
    pub fn new(velocities: &'a mut [Vector]) -> Self {
        Self {
            first: velocities.as_mut_ptr(),
            len: velocities.len(),
            held: PhantomData,
        }
    }

    /// The velocity of a particle.
    ///
    /// # Safety
    ///
    /// No other thread writes the velocity of this particle while this
    /// one reads it.
    ///
    /// # Panics
    ///
    /// If the cell has no such particle.
    pub unsafe fn get(&self, particle: usize) -> Vector {
        assert!(particle < self.len, "there is no such particle in the cell");
        // SAFETY: the particle is one of the cell, which is held, and by
        // the promise of the caller no one writes it now.
        unsafe { self.first.add(particle).read() }
    }

    /// Sets the velocity of a particle.
    ///
    /// # Safety
    ///
    /// No other thread reads or writes the velocity of this particle
    /// while this one writes it.
    ///
    /// # Panics
    ///
    /// If the cell has no such particle.
    pub unsafe fn set(&self, particle: usize, velocity: Vector) {
        assert!(particle < self.len, "there is no such particle in the cell");
        // SAFETY: the particle is one of the cell, which is held, and by
        // the promise of the caller no one else reads or writes it now.
        unsafe { self.first.add(particle).write(velocity) }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_part_of_a_piece_of_work_is_done_once() {
        for processors in [1, 2, 5] {
            let hands = Hands::<u64>::new(processors);
            let done: Vec<AtomicU64> = (0..1000).map(|_| AtomicU64::new(0)).collect();
            let part = |work: u64, at: usize| {
                done[at].fetch_add(work, Relaxed);
            };
            hands.at_work(
                || hands.follow(part),
                || {
                    // Three pieces of work, one of them of a single part
                    // and one of none.
                    hands.all(1, 1000, |at| part(1, at));
                    hands.all(10, 1, |at| part(10, at));
                    hands.all(100, 0, |at| part(100, at));
                    hands.all(1000, 300, |at| part(1000, at));
                },
            );
            for (at, done) in done.iter().enumerate() {
                let due = 1 + if at == 0 { 10 } else { 0 } + if at < 300 { 1000 } else { 0 };
                assert_eq!(done.load(Relaxed), due, "part {at} on {processors}");
            }
        }
    }

    #[test]
    fn a_part_has_the_same_random_numbers_whoever_takes_it() {
        let mut a = stream_of(7, 3);
        let mut b = stream_of(7, 3);
        let mut other = stream_of(7, 4);
        let first = a.next_u64();
        assert_eq!(first, b.next_u64());
        assert_ne!(first, other.next_u64());
    }

    #[test]
    #[should_panic(expected = "a thread of the step failed")]
    fn the_work_stops_if_a_thread_fails() {
        let hands = Hands::<()>::new(3);
        // The leading thread stays in its first part until another thread
        // has failed, which each does at its first part.
        let of_the_lead = |_: usize| {
            let mut turns = 0;
            while !hands.failed.load(SeqCst) {
                wait(&mut turns);
            }
        };
        hands.at_work(
            || hands.follow(|(), _| panic!("this part fails")),
            || hands.all((), 64, of_the_lead),
        );
    }
}
