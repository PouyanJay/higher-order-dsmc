//! What a test is asked to run with.

use std::collections::BTreeSet;

use hdsmc::random::Rng;
use serde::{Deserialize, Serialize};

use crate::method::Method;

/// The largest whole number that a page can hand over without loss: seeds
/// are kept below it.
const LARGEST_SEED: u64 = 1 << 53;

/// A request for a test. Only the number of the test is needed: whatever
/// else is left out is what the test itself gives in [`Settings`].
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
        }
    }

    /// The methods and the steps of the test: every method with every
    /// collision fraction that it can take.
    pub fn cases(&self) -> Vec<(Method, f64)> {
        let mut cases = Vec::new();
        for &method in &self.methods {
            for &zeta in &self.collision_fractions {
                if method.takes(zeta) {
                    cases.push((method, zeta));
                }
            }
        }
        cases
    }

    /// The seed of each run.
    pub fn seeds(&self) -> Vec<u64> {
        (0..self.runs as u64).map(|run| self.seed + run).collect()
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
        Method::HDsmc(order) => 100 + order as u64,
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
