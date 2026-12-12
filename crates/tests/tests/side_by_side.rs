//! The checks on Test 15, the same collisions side by side: what it hands
//! back, what it refuses, and that the gas of a seed is the same however
//! many processors its collisions are made on. The times themselves are
//! of the machine and are not checked.
//!
//! And one on Bird's scheme with its pairs in batches as a method of the
//! other tests: it follows the exact answer as Bird's scheme does.

use hdsmc_tests::{Method, Request, TestResult, describe, run};

fn request(json: &str) -> Request {
    serde_json::from_str(json).unwrap()
}

fn ask(json: &str) -> TestResult {
    run(&request(json)).unwrap()
}

fn refused(json: &str) -> String {
    run(&request(json)).unwrap_err()
}

/// A cell large enough for its collisions to be made side by side, and a
/// run short enough for a check.
const SMALL: &str = r#""particles": 20000, "runs": 2, "time": 1.5"#;

#[test]
fn test_15_times_every_method_on_every_number_of_processors() {
    let result = ask(&format!(
        r#"{{"test": 15, {SMALL}, "processors": [1, 2, 3]}}"#
    ));
    assert_eq!(result.test, 15);
    assert_eq!(result.title, "The same collisions, side by side");
    assert_eq!(result.particles, 20_000);
    assert_eq!(result.seeds, [1, 2]);
    assert_eq!(result.parameters["steps"], 5.0);
    assert_eq!(result.parameters["steps_not_timed"], 2.0);
    assert!(result.parameters["processors_of_the_machine"] >= 1.0);
    assert!(result.cells_large_enough);

    let methods: Vec<Method> = result.curves.iter().map(|curve| curve.method).collect();
    assert_eq!(
        methods,
        [
            Method::Bird,
            Method::BirdInBatches,
            Method::HDsmc(1),
            Method::HDsmc(2),
            Method::HDsmc(3)
        ]
    );
    let of_bird = result.curves[0].points[0].measured.mean;
    for curve in &result.curves {
        assert_eq!(curve.collision_fraction, Some(0.3));
        assert!(curve.quantity.contains("milliseconds"));
        // Bird's scheme is timed on one processor, and the others on each
        // number that was asked for.
        let on: Vec<f64> = curve.points.iter().map(|point| point.x).collect();
        if curve.method == Method::Bird {
            assert_eq!(on, [1.0]);
        } else {
            assert_eq!(on, [1.0, 2.0, 3.0]);
        }
        let on_one = curve.points[0].measured.mean;
        for point in &curve.points {
            assert!(point.measured.mean > 0.0 && point.measured.runs == 2);
            // Held against Bird's scheme on one processor.
            assert_eq!(point.exact, of_bird);
            assert!((point.off.mean - (point.measured.mean - of_bird)).abs() < 1e-9);
            assert!((point.predicted.unwrap() - on_one / point.x).abs() < 1e-12);
            // Equal work: ζ/2 pairs a particle and a step.
            let pairs = point.pairs_for_each_particle.unwrap();
            assert!((pairs / 0.15 - 1.0).abs() < 2e-3, "{pairs}");
        }
        // Five steps of 3000 pairs in each of two runs, counted once and
        // not once for each number of processors.
        assert_eq!(curve.counted.steps, 10);
        assert!(curve.counted.collisions.abs_diff(30_000) < 60);
        assert_eq!(curve.counted.kin_paired, 0);
        assert!(curve.counted.cells_large_enough);
    }

    // The time with the collisions made one by one, for each order, and
    // the time of Bird's scheme.
    assert_eq!(result.lines.len(), 4);
    assert!(
        result.lines[..3]
            .iter()
            .all(|line| line.method.unwrap().order().is_some())
    );
    for line in &result.lines {
        assert_eq!(line.x, [1.0, 3.0]);
        assert!(line.y[0] > 0.0 && line.y[0] == line.y[1]);
    }
    assert_eq!(result.lines[3].method, Some(Method::Bird));
    assert_eq!(result.lines[3].y[0], of_bird);

    let said = result.notes.join(" ");
    assert!(said.contains("the one test whose numbers a seed does not fix"));
    assert!(said.contains("the same, to the last digit, on every number of processors"));
    // The pairs of Bird's scheme fell into a handful of batches.
    let batches: usize = said
        .split("fell into ")
        .nth(1)
        .and_then(|rest| rest.split(' ').next())
        .and_then(|batches| batches.parse().ok())
        .expect("the note gives the batches of Bird's scheme");
    assert!((3..=12).contains(&batches), "{batches}");
    // A quarter of the pairs of Bird's scheme wait for an earlier pair at
    // this step: 1 - (1 - e^{-2ζ}) / 2ζ of them.
    let waiting = 100.0 * (1.0 - (1.0 - (-0.6_f64).exp()) / 0.6);
    assert!((waiting - 24.8).abs() < 0.05);
    let written: f64 = said
        .split("at a step of 0.3, ")
        .nth(1)
        .and_then(|rest| rest.split('%').next())
        .and_then(|share| share.parse().ok())
        .expect("the note gives the share of the pairs that wait");
    // In the 3000 pairs of this cell the share is known to 0.8.
    assert!((written - waiting).abs() < 4.0, "{written}");
}

#[test]
fn what_a_seed_fixes_is_the_same_at_every_run_of_test_15() {
    // The times of two runs differ. What the collision steps counted, and
    // with it the gas, does not.
    let ask_once = || {
        ask(&format!(
            r#"{{"test": 15, {SMALL}, "processors": [1, 4], "methods": ["hdsmc-2", "hdsmc-4"],
                "collision_fractions": [0.2, 0.3], "seed": 31}}"#
        ))
    };
    let (first, second) = (ask_once(), ask_once());
    assert_eq!(first.curves.len(), 4);
    for (a, b) in first.curves.iter().zip(&second.curves) {
        assert_eq!(a.counted, b.counted);
        assert_eq!(a.label, b.label);
        assert!(a.label.contains("at a step of"));
        assert_eq!(a.points.len(), 2);
    }
    assert_eq!(first.notes, second.notes);
    // Bird's scheme is not asked for, and is timed all the same: the
    // others are held against it.
    assert!(
        first
            .curves
            .iter()
            .all(|curve| curve.method != Method::Bird)
    );
    assert!(first.curves[0].points[0].exact > 0.0);
    assert_eq!(first.lines.len(), 6);
}

#[test]
fn test_15_refuses_what_it_cannot_time() {
    let with = |rest: &str| refused(&format!(r#"{{"test": 15, {SMALL}, {rest}}}"#));
    assert!(with(r#""processors": []"#).contains("between 1 and 256"));
    assert!(with(r#""processors": [0, 2]"#).contains("between 1 and 256"));
    assert!(with(r#""processors": [1, 300]"#).contains("between 1 and 256"));
    assert!(with(r#""processors": [2, 1]"#).contains("must rise"));
    assert!(with(r#""processors": [2, 2]"#).contains("must rise"));
    // Nanbu's scheme is the first order of H-DSMC here, and the exact
    // weights have no step of this kind.
    assert!(with(r#""methods": ["nanbu"]"#).contains("hdsmc-1 being Nanbu's scheme"));
    // Bird's scheme in batches alone is timed, against Bird's scheme.
    let batches = ask(&format!(
        r#"{{"test": 15, {SMALL}, "methods": ["bird-in-batches"], "processors": [2]}}"#
    ));
    assert_eq!(batches.curves.len(), 1);
    assert_eq!(batches.lines.len(), 1);
    assert_eq!(batches.curves[0].points[0].x, 2.0);
    assert!(with(r#""methods": ["exact-weights"]"#).contains("side by side"));
    // A cell too small to be shared out, and a run with no step to time.
    let small = refused(r#"{"test": 15, "particles": 5000, "runs": 1, "time": 1.5}"#);
    assert!(small.contains("too small"), "{small}");
    let short = refused(r#"{"test": 15, "particles": 20000, "runs": 1, "time": 0.6}"#);
    assert!(short.contains("not timed"), "{short}");
}

#[test]
fn test_15_is_described_with_its_processors() {
    let described = describe();
    let test = described.tests.iter().find(|test| test.test == 15).unwrap();
    assert!(!test.browser);
    assert_eq!(test.gas, "Maxwell molecules");
    assert_eq!(test.request.processors.as_deref(), Some(&[1, 2, 4, 8][..]));
    assert_eq!(test.request.methods.as_ref().unwrap().len(), 5);
    assert_eq!(test.request.particles, Some(4_000_000));
    assert_eq!(
        test.request.collision_fractions.as_deref(),
        Some(&[0.3][..])
    );
    // No other test gives a number of processors.
    for other in described.tests.iter().filter(|test| test.test != 15) {
        assert!(other.request.processors.is_none());
        assert!(
            !serde_json::to_string(&other.request)
                .unwrap()
                .contains("processors")
        );
    }
}

#[test]
fn birds_scheme_in_batches_follows_the_exact_answer_in_the_other_tests() {
    // Test 14, longer and longer steps: Bird's scheme has no error at any
    // of them, in a cell too small to be sorted, where it is Bird's
    // scheme as it stands, and in one large enough.
    for particles in [4000, 40_000] {
        let result = ask(&format!(
            r#"{{"test": 14, "particles": {particles}, "runs": 24,
                "methods": ["bird-in-batches", "bird"]}}"#
        ));
        assert_eq!(result.curves.len(), 2);
        let in_batches = &result.curves[0];
        assert_eq!(in_batches.method, Method::BirdInBatches);
        assert_eq!(in_batches.points.last().unwrap().x, 3.0);
        for point in &in_batches.points {
            assert!(
                point.off.mean.abs() <= 4.0 * point.off.error,
                "at a step of {}: off by {} ± {}",
                point.x,
                point.off.mean,
                point.off.error
            );
        }
        assert!(in_batches.counted.cells_large_enough);
    }
}
