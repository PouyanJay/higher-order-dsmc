//! What a test hands back: its measurements with their spread, the exact
//! answers beside them, and what its collision steps counted.

use std::collections::BTreeMap;

use hdsmc::Tally;
use serde::{Deserialize, Serialize};

use crate::method::Method;

/// A number measured in several runs that differ only in their seed.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Measured {
    /// The mean of the runs.
    pub mean: f64,
    /// The spread of the runs about their mean: their standard deviation.
    /// Nothing can be said of it from one run, and it is then zero.
    pub spread: f64,
    /// How far the mean itself may be off: the spread over the square root
    /// of the number of runs.
    pub error: f64,
    /// The number of runs.
    pub runs: usize,
}

impl Measured {
    /// The mean and the spread of the given runs.
    pub fn of(samples: &[f64]) -> Self {
        let runs = samples.len();
        let n = runs as f64;
        let mean = samples.iter().sum::<f64>() / n;
        let spread = if runs > 1 {
            let squares: f64 = samples.iter().map(|s| (s - mean) * (s - mean)).sum();
            (squares / (n - 1.0)).sqrt()
        } else {
            0.0
        };
        Self {
            mean,
            spread,
            error: spread / n.sqrt(),
            runs,
        }
    }

    /// A number that is known and not measured.
    pub fn known(value: f64, runs: usize) -> Self {
        Self {
            mean: value,
            spread: 0.0,
            error: 0.0,
            runs,
        }
    }
}

/// One point of a curve.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Point {
    /// Where the point is along the axis that the test names.
    pub x: f64,
    /// What the point is of, where the points of a curve are of different
    /// quantities (Test 4).
    pub quantity: Option<String>,
    /// What was measured.
    pub measured: Measured,
    /// The exact answer.
    pub exact: f64,
    /// What the method is to give, by its order. Nothing where there is no
    /// formula for it.
    pub predicted: Option<f64>,
    /// The measurement less the exact answer, taken run by run: the error
    /// of the method, with its own spread.
    pub off: Measured,
    /// The pairs that a step selected, for each particle (Test 14).
    pub pairs_for_each_particle: Option<f64>,
}

/// What the collision steps of a curve counted, added up over its runs.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Counted {
    /// The collision steps.
    pub steps: u64,
    /// The pairs selected, dummy collisions among them.
    pub collisions: u64,
    /// The pairs that the acceptance test turned down.
    pub dummy_collisions: u64,
    /// The pairs whose collision rate was above the bound.
    pub above_the_bound: u64,
    /// The pairs of two particles that had met already in their step.
    pub kin_paired: u64,
    /// The times an odd number could not be made even.
    pub left_odd: u64,
    /// The collisions that the cell had too few particles to make.
    pub collisions_not_made: u64,
    /// The particles owed to a group and not carried to the next step.
    pub owed_let_go: f64,
    /// The last four together, for every thousand collisions.
    pub in_a_thousand: f64,
    /// Whether that is no more than a cell large enough for its order
    /// counts.
    pub cells_large_enough: bool,
    /// The particles that the steps gave velocities drawn from a gas in
    /// equilibrium, in the place of collisions: the time relaxed method
    /// alone does. Not written where there were none.
    #[serde(default, skip_serializing_if = "is_nothing")]
    pub replaced: u64,
}

fn is_nothing(count: &u64) -> bool {
    *count == 0
}

impl From<&Tally> for Counted {
    fn from(tally: &Tally) -> Self {
        Self {
            steps: tally.steps,
            collisions: tally.collisions,
            dummy_collisions: tally.dummy_collisions,
            above_the_bound: tally.above_the_bound,
            kin_paired: tally.kin_paired,
            left_odd: tally.left_odd,
            collisions_not_made: tally.collisions_not_made,
            owed_let_go: tally.owed_let_go,
            in_a_thousand: tally.counted_in_a_thousand(),
            cells_large_enough: tally.check().is_ok(),
            replaced: tally.replaced,
        }
    }
}

/// The measurements of one method at one step, or along the steps.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Curve {
    /// What is measured along the curve.
    pub quantity: String,
    /// The method.
    pub method: Method,
    /// The name of the method, as the article writes it.
    pub label: String,
    /// The collision fraction of every step of the curve. Nothing where
    /// the collision fraction is what the curve is drawn against.
    pub collision_fraction: Option<f64>,
    /// The longest step that the method takes. Nothing if it takes any.
    pub longest_step: Option<f64>,
    /// The points.
    pub points: Vec<Point>,
    /// What the collision steps counted.
    pub counted: Counted,
}

/// A line that is known and not measured: the exact answer, or what a
/// method is to give by its order.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Line {
    /// What the line is.
    pub name: String,
    /// The quantity it is of, where a test has more than one.
    pub quantity: Option<String>,
    /// The method it is for, if it is for one.
    pub method: Option<Method>,
    /// The collision fraction it is for, if it is for one.
    pub collision_fraction: Option<f64>,
    /// Along the axis of the test.
    pub x: Vec<f64>,
    /// The line itself.
    pub y: Vec<f64>,
}

/// The result of a test.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TestResult {
    /// The number of the test in the article.
    pub test: u32,
    /// The name of the test.
    pub title: String,
    /// The gas.
    pub gas: String,
    /// The version of the code.
    pub version: String,
    /// What the curves are drawn against.
    pub x: String,
    /// The particles of the cell.
    pub particles: usize,
    /// The seed of each run.
    pub seeds: Vec<u64>,
    /// Every other number that the test was run with, by its name.
    pub parameters: BTreeMap<String, f64>,
    /// The measurements.
    pub curves: Vec<Curve>,
    /// The lines that are known.
    pub lines: Vec<Line>,
    /// Whether every curve had cells large enough for its order. A test
    /// that had not is not to be shown as a result of the method.
    pub cells_large_enough: bool,
    /// What a reader of the result is to know besides.
    pub notes: Vec<String>,
}

impl TestResult {
    /// Sets `cells_large_enough` from the curves, and says in the notes
    /// which of them were too small.
    pub(crate) fn judge_the_cells(&mut self) {
        self.cells_large_enough = true;
        for curve in &self.curves {
            if !curve.counted.cells_large_enough {
                self.cells_large_enough = false;
                let step = curve
                    .collision_fraction
                    .map_or(String::new(), |zeta| format!(" at a step of {zeta}"));
                self.notes.push(format!(
                    "{}{step}: the cell was too small for its steps. {:.3} was counted in every \
                     thousand collisions, and 1 is the most that leaves a step right.",
                    curve.label, curve.counted.in_a_thousand
                ));
            }
        }
    }
}

/// `count` numbers from `from` to `to`, both among them, evenly apart.
pub(crate) fn evenly(from: f64, to: f64, count: usize) -> Vec<f64> {
    (0..count)
        .map(|i| from + (to - from) * i as f64 / (count - 1) as f64)
        .collect()
}
