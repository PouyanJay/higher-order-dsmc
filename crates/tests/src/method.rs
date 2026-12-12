//! The methods that a test compares, and one collision step of any of them.

use std::fmt;
use std::str::FromStr;

use baselines::{Bird, BirdInBatches, Nanbu, Remainder};
use hdsmc::gas::GasModel;
use hdsmc::probabilities::{Exact, Probabilities, Series};
use hdsmc::random::Rng;
use hdsmc::step::{Cell, CollisionStep, Report, StepError};
use hdsmc::vector::Vector;
use hdsmc::{Carry, HDsmc};
use serde::{Deserialize, Deserializer, Serialize, Serializer};

use crate::exact::series_of_the_exponential;

/// The share of the particles that the exact weights give up above their
/// highest group, at the step they are made for.
const LUMPED_SHARE: f64 = 1e-6;

/// The highest order of H-DSMC that a test takes.
pub const HIGHEST_ORDER: usize = 8;

/// A method for the collision step.
///
/// In a request and in a result it is written as a word: `bird`, `nanbu`,
/// `hdsmc-2` (H-DSMC of the second order, and so on for the other orders),
/// `exact-weights` and `bird-in-batches`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Method {
    /// Bird's DSMC, the no time counter scheme.
    Bird,
    /// Nanbu's scheme, Eq. (7), in Babovsky's form.
    Nanbu,
    /// H-DSMC of the given order, Eq. (22).
    HDsmc(usize),
    /// The groups of H-DSMC with the exact weights of Eq. (24).
    ExactWeights,
    /// Bird's DSMC with the pairs of a step sorted into batches that are
    /// made at once on several processors. It is Bird's scheme, made
    /// another way: Test 15 times it, and in a cell too small to be
    /// worth sorting it is Bird's scheme as it stands.
    BirdInBatches,
}

impl Method {
    /// The name of the method, as the article writes it.
    pub fn label(&self) -> String {
        match self {
            Self::Bird => "Bird's DSMC".to_string(),
            Self::Nanbu => "Nanbu's scheme".to_string(),
            Self::HDsmc(order) => {
                let which = match order {
                    1 => "first".to_string(),
                    2 => "second".to_string(),
                    3 => "third".to_string(),
                    4 => "fourth".to_string(),
                    5 => "fifth".to_string(),
                    6 => "sixth".to_string(),
                    7 => "seventh".to_string(),
                    8 => "eighth".to_string(),
                    other => format!("{other}th"),
                };
                format!("H-DSMC of the {which} order")
            }
            Self::ExactWeights => "The exact weights".to_string(),
            Self::BirdInBatches => "Bird's DSMC, its pairs in batches".to_string(),
        }
    }

    /// The longest step that the method takes, as a collision fraction.
    /// Nothing, if it takes a step of any length.
    pub fn longest_step(&self) -> Option<f64> {
        match self {
            Self::Bird | Self::ExactWeights | Self::BirdInBatches => None,
            Self::Nanbu => Some(Nanbu::LONGEST_STEP),
            Self::HDsmc(order) => Some(Series::new(*order).longest_step()),
        }
    }

    /// Whether the method takes a step of the collision fraction `zeta`.
    pub fn takes(&self, zeta: f64) -> bool {
        self.longest_step()
            .is_none_or(|longest| zeta <= longest * (1.0 + 1e-12))
    }

    /// The order of the method in the time step. Nothing for the two that
    /// have no error of the time step in one cell of Maxwell molecules.
    pub fn order(&self) -> Option<usize> {
        match self {
            Self::Bird | Self::ExactWeights | Self::BirdInBatches => None,
            Self::Nanbu => Some(1),
            Self::HDsmc(order) => Some(*order),
        }
    }

    /// What one step of the method leaves of a quantity that is linear in
    /// the distribution and relaxes at one rate, when the step is `x`
    /// relaxation times long: `Σ_{k ≤ m} (-x)^k / k!` for the order `m`,
    /// Eq. (34), and `e^{-x}` for a method with no error of the time step.
    pub fn leaves(&self, x: f64) -> f64 {
        match self.order() {
            Some(order) => series_of_the_exponential(-x, order),
            None => hdsmc::math::exp(-x),
        }
    }
}

impl fmt::Display for Method {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Bird => write!(f, "bird"),
            Self::Nanbu => write!(f, "nanbu"),
            Self::HDsmc(order) => write!(f, "hdsmc-{order}"),
            Self::ExactWeights => write!(f, "exact-weights"),
            Self::BirdInBatches => write!(f, "bird-in-batches"),
        }
    }
}

impl FromStr for Method {
    type Err = String;

    fn from_str(word: &str) -> Result<Self, String> {
        match word {
            "bird" => Ok(Self::Bird),
            "nanbu" => Ok(Self::Nanbu),
            "exact-weights" => Ok(Self::ExactWeights),
            "bird-in-batches" => Ok(Self::BirdInBatches),
            _ => word
                .strip_prefix("hdsmc-")
                .and_then(|order| order.parse().ok())
                .filter(|order| (1..=HIGHEST_ORDER).contains(order))
                .map(Self::HDsmc)
                .ok_or_else(|| {
                    format!(
                        "\"{word}\" is not a method: bird, nanbu, exact-weights, \
                         bird-in-batches, or hdsmc-1 to hdsmc-{HIGHEST_ORDER}"
                    )
                }),
        }
    }
}

impl Serialize for Method {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        serializer.collect_str(self)
    }
}

impl<'de> Deserialize<'de> for Method {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        String::deserialize(deserializer)?
            .parse()
            .map_err(serde::de::Error::custom)
    }
}

/// The collision step of a method, with what it keeps for the one cell of
/// a test.
#[derive(Debug, Clone)]
pub struct Scheme {
    step: Step,
}

#[derive(Debug, Clone)]
enum Step {
    Bird(Bird, Remainder),
    Nanbu(Nanbu, Remainder),
    Series(HDsmc<Series>, Carry),
    Exact(HDsmc<Exact>, Carry),
    InBatches(BirdInBatches, Remainder),
}

impl Scheme {
    /// The collision step of `method`, for steps of the collision fraction
    /// `zeta` at the most. Only the exact weights need the step: their
    /// highest group is set from it.
    pub fn new(method: Method, zeta: f64) -> Self {
        let step = match method {
            Method::Bird => Step::Bird(Bird::new(), Remainder::default()),
            Method::Nanbu => Step::Nanbu(Nanbu::new(), Remainder::default()),
            Method::HDsmc(order) => Step::Series(HDsmc::of_order(order), Carry::default()),
            Method::ExactWeights => Step::Exact(
                HDsmc::new(Exact::up_to(zeta, LUMPED_SHARE)),
                Carry::default(),
            ),
            Method::BirdInBatches => Step::InBatches(BirdInBatches::new(), Remainder::default()),
        };
        Self { step }
    }

    /// Forgets what is kept for the cell: the next step is the first of a
    /// new cell.
    pub fn begin_a_new_cell(&mut self) {
        match &mut self.step {
            Step::Bird(_, memory) | Step::Nanbu(_, memory) | Step::InBatches(_, memory) => {
                *memory = Remainder::default()
            }
            Step::Series(_, memory) | Step::Exact(_, memory) => *memory = Carry::default(),
        }
    }

    /// The shares of the groups at the collision fraction `zeta`, for a
    /// method that has groups.
    pub fn shares(&self, zeta: f64) -> Option<Vec<f64>> {
        match &self.step {
            Step::Bird(..) | Step::Nanbu(..) | Step::InBatches(..) => None,
            Step::Series(step, _) => Some(step.probabilities().shares(zeta)),
            Step::Exact(step, _) => Some(step.probabilities().shares(zeta)),
        }
    }

    /// One collision step in the cell of the test, whose number density is
    /// one: the cell is as large as it has particles.
    pub fn collide<G: GasModel + ?Sized>(
        &mut self,
        velocities: &mut [Vector],
        time_step: f64,
        gas: &G,
        rng: &mut Rng,
    ) -> Result<Report, StepError> {
        let volume = velocities.len().max(1) as f64;
        self.collide_in(Cell::new(velocities, volume, 1.0), time_step, gas, rng)
    }

    /// One collision step in the cell of a test of a mixture, whose number
    /// density is one: `gases[i]` is the gas of particle `i`.
    pub fn collide_a_mixture<G: GasModel + ?Sized>(
        &mut self,
        velocities: &mut [Vector],
        gases: &[u8],
        time_step: f64,
        gas: &G,
        rng: &mut Rng,
    ) -> Result<Report, StepError> {
        let volume = velocities.len().max(1) as f64;
        let cell = Cell::new(velocities, volume, 1.0).of_gases(gases);
        self.collide_in(cell, time_step, gas, rng)
    }

    fn collide_in<G: GasModel + ?Sized>(
        &mut self,
        cell: Cell<'_>,
        time_step: f64,
        gas: &G,
        rng: &mut Rng,
    ) -> Result<Report, StepError> {
        match &mut self.step {
            Step::Bird(step, memory) => step.collide(cell, memory, time_step, gas, rng),
            Step::Nanbu(step, memory) => step.collide(cell, memory, time_step, gas, rng),
            Step::Series(step, memory) => step.collide(cell, memory, time_step, gas, rng),
            Step::Exact(step, memory) => step.collide(cell, memory, time_step, gas, rng),
            Step::InBatches(step, memory) => step.collide(cell, memory, time_step, gas, rng),
        }
    }
}

/// What a cell among many keeps from one step to the next, whichever the
/// method: each method uses its own part.
#[derive(Debug, Clone, Default)]
pub struct Kept {
    remainder: Remainder,
    carry: Carry,
}

/// The collision step of a method for the cells of a domain, which holds
/// for each cell what the method keeps.
#[derive(Debug, Clone)]
pub struct InCells {
    step: OfCells,
}

#[derive(Debug, Clone)]
enum OfCells {
    Bird(Bird),
    Nanbu(Nanbu),
    Series(HDsmc<Series>),
    Exact(HDsmc<Exact>),
    InBatches(BirdInBatches),
}

impl InCells {
    /// The collision step of `method`, for steps of the collision fraction
    /// `zeta` at the most. Only the exact weights need the step: their
    /// highest group is set from it.
    pub fn new(method: Method, zeta: f64) -> Self {
        let step = match method {
            Method::Bird => OfCells::Bird(Bird::new()),
            Method::Nanbu => OfCells::Nanbu(Nanbu::new()),
            Method::HDsmc(order) => OfCells::Series(HDsmc::of_order(order)),
            Method::ExactWeights => OfCells::Exact(HDsmc::new(Exact::up_to(zeta, LUMPED_SHARE))),
            Method::BirdInBatches => OfCells::InBatches(BirdInBatches::new()),
        };
        Self { step }
    }
}

impl CollisionStep for InCells {
    type Memory = Kept;

    fn collide<G: GasModel + ?Sized>(
        &mut self,
        cell: Cell<'_>,
        memory: &mut Kept,
        time_step: f64,
        gas: &G,
        rng: &mut Rng,
    ) -> Result<Report, StepError> {
        match &mut self.step {
            OfCells::Bird(step) => step.collide(cell, &mut memory.remainder, time_step, gas, rng),
            OfCells::Nanbu(step) => step.collide(cell, &mut memory.remainder, time_step, gas, rng),
            OfCells::Series(step) => step.collide(cell, &mut memory.carry, time_step, gas, rng),
            OfCells::Exact(step) => step.collide(cell, &mut memory.carry, time_step, gas, rng),
            OfCells::InBatches(step) => {
                step.collide(cell, &mut memory.remainder, time_step, gas, rng)
            }
        }
    }
}
