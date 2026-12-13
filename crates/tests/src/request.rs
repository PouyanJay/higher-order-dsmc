//! What a test is asked to run with.

use std::collections::BTreeSet;

use hdsmc::random::Rng;
use serde::{Deserialize, Serialize};

use crate::flow::{Gas, ROOM_FOR_THE_DENSEST_CELL, Turns};
use crate::method::Method;

/// The largest whole number that a page can hand over without loss: seeds
/// are kept below it.
const LARGEST_SEED: u64 = 1 << 53;

/// A request for a test. Only the number of the test is needed: whatever
/// else is left out is what the test itself gives, in [`Settings`] for a
/// test of one cell and in [`Flow`] for a test of a flow.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
#[serde(deny_unknown_fields, default)]
pub struct Request {
    /// The number of the test in the article.
    pub test: u32,
    /// The particles of the cell.
    pub particles: Option<usize>,
    /// The runs, which differ only in their seed.
    pub runs: Option<usize>,
    /// The seed of the first run. Each run after it has the next number.
    pub seed: Option<u64>,
    /// The collision fractions of the steps.
    pub collision_fractions: Option<Vec<f64>>,
    /// The methods.
    pub methods: Option<Vec<Method>>,
    /// How long the gas is followed: in mean collision times, and in
    /// Test 2 in mean times between the collisions of a beam particle.
    pub time: Option<f64>,
    /// The share of the particles that are the beam.
    pub beam_share: Option<f64>,
    /// The speed of the beam, in thermal speeds `√(kT/m)`.
    pub beam_speed: Option<f64>,
    /// The cells between the two planes. This and what follows are of the
    /// tests of a flow alone, and a test of one cell does not write them.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cells: Option<usize>,
    /// The distance between the two planes, or the length of a wave.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub length: Option<f64>,
    /// How long a steady flow is left to settle before it is measured.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub settle: Option<f64>,
    /// The gas.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub gas: Option<Gas>,
    /// The speed of the sliding wall, or of the wave.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub wall_speed: Option<f64>,
    /// The temperatures of the two walls: of the one at `x = 0` first.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub wall_temperatures: Option<[f64; 2]>,
    /// How the free flight and the collisions take their turns.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub turns: Option<Vec<Turns>>,
    /// The collision fraction of the run at a step so short that the
    /// method no longer matters, made with Bird's scheme. Nothing, written
    /// as 0, for no such run.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub short_step: Option<f64>,
    /// The runs of the shear wave of Test 5, and the length of the wave.
    /// No runs, for the sheared flow alone.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub wave_runs: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub wave_length: Option<f64>,
    /// The radii of the inner and the outer cylinder. This and what
    /// follows are of the tests of a gas between two cylinders, where
    /// `cells` are the shells between them.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub radii: Option<[f64; 2]>,
    /// The speeds of the surface of the inner cylinder: one flow for each.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub wall_speeds: Option<Vec<f64>>,
    /// The height of the gas along the axis of the cylinders, and the
    /// layers that it is cut into.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub height: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub layers: Option<usize>,
    /// The numbers of processors that the collisions of a step are made
    /// on, one after another. This is of Test 15 alone.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub processors: Option<Vec<usize>>,
    /// The test whose runs a test beyond the article makes with other
    /// methods and at other steps: 5, 9 or 11 for Test 16, and 3 or 5 for
    /// Test 17.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub like_test: Option<u32>,
}

/// What a test runs with: a request, with everything left out filled in.
#[derive(Debug, Clone, PartialEq)]
pub struct Settings {
    pub particles: usize,
    pub runs: usize,
    pub seed: u64,
    pub collision_fractions: Vec<f64>,
    pub methods: Vec<Method>,
    pub time: f64,
    pub beam_share: f64,
    pub beam_speed: f64,
}

/// The four methods of every comparison.
pub fn methods_of_every_comparison() -> Vec<Method> {
    vec![
        Method::Bird,
        Method::Nanbu,
        Method::HDsmc(2),
        Method::HDsmc(3),
    ]
}

/// The three steps of every comparison.
pub fn steps_of_every_comparison() -> Vec<f64> {
    vec![0.1, 0.3, 0.5]
}

impl Request {
    /// Fills in what the request leaves out from `given`, and checks every
    /// number.
    pub fn settings(&self, given: Settings) -> Result<Settings, String> {
        let settings = Settings {
            particles: self.particles.unwrap_or(given.particles),
            runs: self.runs.unwrap_or(given.runs),
            seed: self.seed.unwrap_or(given.seed),
            collision_fractions: self
                .collision_fractions
                .clone()
                .unwrap_or(given.collision_fractions),
            methods: self.methods.clone().unwrap_or(given.methods),
            time: self.time.unwrap_or(given.time),
            beam_share: self.beam_share.unwrap_or(given.beam_share),
            beam_speed: self.beam_speed.unwrap_or(given.beam_speed),
        };

        if !(100..=10_000_000).contains(&settings.particles) {
            return Err("the particles must be between 100 and 10 000 000".to_string());
        }
        if !(1..=100_000).contains(&settings.runs) {
            return Err("the runs must be between 1 and 100 000".to_string());
        }
        if settings.seed > LARGEST_SEED - settings.runs as u64 {
            return Err("the seed must be below 2^53".to_string());
        }
        if settings.collision_fractions.is_empty() || settings.methods.is_empty() {
            return Err("a test needs a method and a collision fraction".to_string());
        }
        for &zeta in &settings.collision_fractions {
            if !(zeta.is_finite() && zeta > 0.0 && zeta <= 20.0) {
                return Err(format!(
                    "{zeta} is not a collision fraction: above 0, and 20 at the most"
                ));
            }
        }
        let bits: BTreeSet<u64> = settings
            .collision_fractions
            .iter()
            .map(|zeta| zeta.to_bits())
            .collect();
        let methods: BTreeSet<Method> = settings.methods.iter().copied().collect();
        if bits.len() != settings.collision_fractions.len()
            || methods.len() != settings.methods.len()
        {
            return Err("a method or a collision fraction is given twice".to_string());
        }
        if !(settings.time.is_finite() && settings.time > 0.0 && settings.time <= 1000.0) {
            return Err("the time must be above 0, and 1000 at the most".to_string());
        }
        if !(settings.beam_share > 0.0 && settings.beam_share <= 0.5) {
            return Err(
                "the share of the beam must be above 0, and a half at the most".to_string(),
            );
        }
        if !(settings.beam_speed.is_finite()
            && settings.beam_speed > 0.0
            && settings.beam_speed <= 20.0)
        {
            return Err("the speed of the beam must be above 0, and 20 at the most".to_string());
        }
        Ok(settings)
    }
}

impl Settings {
    /// The request that asks for the test `test` with exactly these
    /// settings.
    pub fn as_request(&self, test: u32) -> Request {
        Request {
            test,
            particles: Some(self.particles),
            runs: Some(self.runs),
            seed: Some(self.seed),
            collision_fractions: Some(self.collision_fractions.clone()),
            methods: Some(self.methods.clone()),
            time: Some(self.time),
            beam_share: Some(self.beam_share),
            beam_speed: Some(self.beam_speed),
            ..Request::default()
        }
    }

    /// The methods and the steps of the test: every method with every
    /// collision fraction that it can take.
    pub fn cases(&self) -> Vec<(Method, f64)> {
        cases(&self.methods, &self.collision_fractions)
    }

    /// The seed of each run.
    pub fn seeds(&self) -> Vec<u64> {
        (0..self.runs as u64).map(|run| self.seed + run).collect()
    }
}

/// Every method with every collision fraction that it can take.
fn cases(methods: &[Method], collision_fractions: &[f64]) -> Vec<(Method, f64)> {
    let mut cases = Vec::new();
    for &method in methods {
        for &zeta in collision_fractions {
            if method.takes(zeta) {
                cases.push((method, zeta));
            }
        }
    }
    cases
}

/// What a test of a flow runs with: a request, with everything left out
/// filled in. A number that a test does not use is there all the same,
/// and changes nothing.
#[derive(Debug, Clone, PartialEq)]
pub struct Flow {
    /// All the particles of the flow.
    pub particles: usize,
    pub runs: usize,
    pub seed: u64,
    pub collision_fractions: Vec<f64>,
    pub methods: Vec<Method>,
    /// How long a steady flow is measured, or an unsteady one followed.
    pub time: f64,
    pub settle: f64,
    pub cells: usize,
    pub length: f64,
    pub gas: Gas,
    pub wall_speed: f64,
    pub wall_temperatures: [f64; 2],
    pub turns: Vec<Turns>,
    /// Zero for no run at a very short step.
    pub short_step: f64,
    pub beam_share: f64,
    pub beam_speed: f64,
    pub wave_runs: usize,
    pub wave_length: f64,
    /// The radii of the inner and the outer cylinder.
    pub radii: [f64; 2],
    /// The speeds of the surface of the inner cylinder.
    pub wall_speeds: Vec<f64>,
    pub height: f64,
    pub layers: usize,
}

impl Request {
    /// Fills in what the request leaves out from `given`, and checks every
    /// number.
    pub fn flow(&self, given: Flow) -> Result<Flow, String> {
        let flow = Flow {
            particles: self.particles.unwrap_or(given.particles),
            runs: self.runs.unwrap_or(given.runs),
            seed: self.seed.unwrap_or(given.seed),
            collision_fractions: self
                .collision_fractions
                .clone()
                .unwrap_or(given.collision_fractions),
            methods: self.methods.clone().unwrap_or(given.methods),
            time: self.time.unwrap_or(given.time),
            settle: self.settle.unwrap_or(given.settle),
            cells: self.cells.unwrap_or(given.cells),
            length: self.length.unwrap_or(given.length),
            gas: self.gas.unwrap_or(given.gas),
            wall_speed: self.wall_speed.unwrap_or(given.wall_speed),
            wall_temperatures: self.wall_temperatures.unwrap_or(given.wall_temperatures),
            turns: self.turns.clone().unwrap_or(given.turns),
            short_step: self.short_step.unwrap_or(given.short_step),
            beam_share: self.beam_share.unwrap_or(given.beam_share),
            beam_speed: self.beam_speed.unwrap_or(given.beam_speed),
            wave_runs: self.wave_runs.unwrap_or(given.wave_runs),
            wave_length: self.wave_length.unwrap_or(given.wave_length),
            radii: self.radii.unwrap_or(given.radii),
            wall_speeds: self.wall_speeds.clone().unwrap_or(given.wall_speeds),
            height: self.height.unwrap_or(given.height),
            layers: self.layers.unwrap_or(given.layers),
        };

        let within = |name: &str, value: f64, least: f64, most: f64| -> Result<(), String> {
            if value.is_finite() && value >= least && value <= most {
                Ok(())
            } else {
                Err(format!("{name} must be between {least} and {most}"))
            }
        };
        if !(100..=10_000_000).contains(&flow.particles) {
            return Err("the particles must be between 100 and 10 000 000".to_string());
        }
        if !(2..=100_000).contains(&flow.runs) {
            return Err("the runs must be between 2 and 100 000".to_string());
        }
        if flow.wave_runs == 1 || flow.wave_runs > 100_000 {
            return Err("the runs of the wave must be none, or between 2 and 100 000".to_string());
        }
        if flow.seed > LARGEST_SEED - flow.runs.max(flow.wave_runs) as u64 {
            return Err("the seed must be below 2^53".to_string());
        }
        if !(2..=100_000).contains(&flow.cells) || flow.cells > flow.particles {
            return Err(
                "the cells must be between 2 and 100 000, and no more than the particles"
                    .to_string(),
            );
        }
        if flow.collision_fractions.is_empty() || flow.methods.is_empty() || flow.turns.is_empty() {
            return Err(
                "a test needs a method, a collision fraction and a turn of flight and collisions"
                    .to_string(),
            );
        }
        for &zeta in &flow.collision_fractions {
            if !(zeta.is_finite() && zeta > 0.0 && zeta <= 20.0) {
                return Err(format!(
                    "{zeta} is not a collision fraction: above 0, and 20 at the most"
                ));
            }
        }
        let bits: BTreeSet<u64> = flow
            .collision_fractions
            .iter()
            .map(|zeta| zeta.to_bits())
            .collect();
        let methods: BTreeSet<Method> = flow.methods.iter().copied().collect();
        let turns: BTreeSet<Turns> = flow.turns.iter().copied().collect();
        if bits.len() != flow.collision_fractions.len()
            || methods.len() != flow.methods.len()
            || turns.len() != flow.turns.len()
        {
            return Err("a method, a collision fraction or a turn is given twice".to_string());
        }
        within("the time", flow.time, 1e-6, 1e7)?;
        within("the time to settle", flow.settle, 0.0, 1e7)?;
        within("the length", flow.length, 1e-3, 1e5)?;
        within("the length of the wave", flow.wave_length, 1e-3, 1e5)?;
        within("the speed of the wall", flow.wall_speed, 0.0, 5.0)?;
        for temperature in flow.wall_temperatures {
            within("the temperature of a wall", temperature, 0.01, 100.0)?;
        }
        within("the short step", flow.short_step, 0.0, 1.0)?;
        within("the share of the beam", flow.beam_share, 1e-6, 0.9)?;
        within("the speed of the beam", flow.beam_speed, 0.1, 20.0)?;
        within("the radius of the outer cylinder", flow.radii[1], 1e-3, 1e5)?;
        within("the radius of the inner cylinder", flow.radii[0], 0.0, 1e5)?;
        if flow.radii[0] >= flow.radii[1] {
            return Err("the outer cylinder must be outside the inner one".to_string());
        }
        within("the height", flow.height, 1e-3, 1e5)?;
        if !(1..=100_000).contains(&flow.layers)
            || flow.layers.saturating_mul(flow.cells) > flow.particles
        {
            return Err(
                "the layers must be between 1 and 100 000, and the cells of all of them no more \
                 than the particles"
                    .to_string(),
            );
        }
        if flow.wall_speeds.is_empty() {
            return Err("a test needs a speed of the inner cylinder".to_string());
        }
        for &speed in &flow.wall_speeds {
            within("a speed of the inner cylinder", speed, 0.0, 5.0)?;
        }
        let speeds: BTreeSet<u64> = flow.wall_speeds.iter().map(|u| u.to_bits()).collect();
        if speeds.len() != flow.wall_speeds.len() {
            return Err("a speed of the inner cylinder is given twice".to_string());
        }
        Ok(flow)
    }
}

impl Flow {
    /// The request that asks for the test `test` with exactly these
    /// settings.
    pub fn as_request(&self, test: u32) -> Request {
        Request {
            test,
            particles: Some(self.particles),
            runs: Some(self.runs),
            seed: Some(self.seed),
            collision_fractions: Some(self.collision_fractions.clone()),
            methods: Some(self.methods.clone()),
            time: Some(self.time),
            beam_share: Some(self.beam_share),
            beam_speed: Some(self.beam_speed),
            cells: Some(self.cells),
            length: Some(self.length),
            settle: Some(self.settle),
            gas: Some(self.gas),
            wall_speed: Some(self.wall_speed),
            wall_temperatures: Some(self.wall_temperatures),
            turns: Some(self.turns.clone()),
            short_step: Some(self.short_step),
            wave_runs: Some(self.wave_runs),
            wave_length: Some(self.wave_length),
            radii: Some(self.radii),
            wall_speeds: Some(self.wall_speeds.clone()),
            height: Some(self.height),
            layers: Some(self.layers),
            processors: None,
            like_test: None,
        }
    }

    /// The methods and the steps of the test: every method with every
    /// collision fraction that it can take in a flow, where its longest
    /// step must leave room for the densest cell,
    /// [`ROOM_FOR_THE_DENSEST_CELL`].
    pub fn cases(&self) -> Vec<(Method, f64)> {
        cases(&self.methods, &self.collision_fractions)
            .into_iter()
            .filter(|&(method, zeta)| method.takes(ROOM_FOR_THE_DENSEST_CELL * zeta))
            .collect()
    }

    /// The methods and the steps that are asked for and left out: the
    /// method takes the step in one cell, and has no room in a flow.
    pub fn left_out(&self) -> Vec<(Method, f64)> {
        cases(&self.methods, &self.collision_fractions)
            .into_iter()
            .filter(|&(method, zeta)| !method.takes(ROOM_FOR_THE_DENSEST_CELL * zeta))
            .collect()
    }

    /// The seed of each run.
    pub fn seeds(&self) -> Vec<u64> {
        (0..self.runs as u64).map(|run| self.seed + run).collect()
    }

    /// The particles of a cell, on average.
    pub fn particles_of_a_cell(&self) -> f64 {
        self.particles as f64 / (self.cells * self.layers) as f64
    }
}

/// The random numbers of one part of a run: of its start, or of one method
/// at one step. Each part has a stream of its own, so that what one method
/// draws does not change what another is given, and every method of a run
/// starts from the same gas.
pub fn stream(seed: u64, part: &[u64]) -> Rng {
    let mut rng = Rng::new(seed);
    for &key in part {
        rng = Rng::new(rng.next_u64() ^ key.wrapping_mul(0x9E37_79B9_7F4A_7C15));
    }
    rng
}

/// The stream of the collisions of one method at one step.
pub fn stream_of(seed: u64, method: Method, zeta: f64, part: u64) -> Rng {
    let method = match method {
        Method::Bird => 1,
        Method::Nanbu => 2,
        Method::ExactWeights => 3,
        Method::BirdInBatches => 4,
        Method::HDsmc(order) => 100 + order as u64,
        Method::TimeRelaxed(order) => 200 + order as u64,
    };
    stream(seed, &[method, zeta.to_bits(), part])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_part_of_a_run_has_a_stream_of_its_own() {
        let first = |mut rng: Rng| rng.next_u64();
        let of = |seed, method, zeta: f64, part| first(stream_of(seed, method, zeta, part));

        // The same part of the same run draws the same numbers.
        let one = of(1, Method::HDsmc(2), 0.3, 0);
        assert_eq!(one, of(1, Method::HDsmc(2), 0.3, 0));

        // Another seed, method, step or part draws others, and so does
        // the start of the run.
        let others = [
            of(2, Method::HDsmc(2), 0.3, 0),
            of(1, Method::HDsmc(3), 0.3, 0),
            of(1, Method::Bird, 0.3, 0),
            of(1, Method::Nanbu, 0.3, 0),
            of(1, Method::ExactWeights, 0.3, 0),
            of(1, Method::HDsmc(2), 0.5, 0),
            of(1, Method::HDsmc(2), 0.3, 1),
            first(stream(1, &[0])),
            first(stream(1, &[1])),
            first(Rng::new(1)),
        ];
        let mut all = others.to_vec();
        all.push(one);
        all.sort_unstable();
        all.dedup();
        assert_eq!(all.len(), others.len() + 1);
    }

    #[test]
    fn a_test_runs_every_method_at_every_step_that_it_takes() {
        let settings = Settings {
            particles: 1000,
            runs: 3,
            seed: 40,
            collision_fractions: vec![0.5, 0.75],
            methods: vec![Method::HDsmc(3), Method::Bird, Method::HDsmc(2)],
            time: 1.0,
            beam_share: 0.1,
            beam_speed: 4.0,
        };
        assert_eq!(
            settings.cases(),
            [
                (Method::HDsmc(3), 0.5),
                (Method::Bird, 0.5),
                (Method::Bird, 0.75),
                (Method::HDsmc(2), 0.5),
            ]
        );
        assert_eq!(settings.seeds(), [40, 41, 42]);
        assert_eq!(Request::default().settings(settings.clone()), Ok(settings));
    }
}
