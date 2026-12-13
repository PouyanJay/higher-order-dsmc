//! How a test is asked for, and what is promised of every answer: the
//! same request gives the same result, a run is known by its seed alone,
//! and a method is not changed by what else is run beside it.

use hdsmc_tests::method::HIGHEST_ORDER;
use hdsmc_tests::{Method, Request, TESTS, TestResult, describe, run, run_json};

fn request(json: &str) -> Request {
    serde_json::from_str(json).expect("a request that can be read")
}

fn ask(json: &str) -> TestResult {
    run(&request(json)).expect("a test that runs")
}

fn refused(json: &str) -> String {
    match serde_json::from_str::<Request>(json) {
        Ok(request) => run(&request).expect_err("a request that is refused"),
        Err(unread) => unread.to_string(),
    }
}

/// The tests of one cell. Those of a flow are asked for in `flows.rs`.
const OF_ONE_CELL: [u32; 6] = [1, 2, 3, 4, 7, 14];

/// A small request for each test.
fn small(test: u32) -> String {
    format!(r#"{{"test": {test}, "particles": 3000, "runs": 3, "seed": 21}}"#)
}

#[test]
fn the_same_request_gives_the_same_result() {
    for test in OF_ONE_CELL {
        let first = ask(&small(test));
        assert_eq!(first, ask(&small(test)), "test {test}");
        assert_eq!(first.test, test);
        assert_eq!(first.seeds, [21, 22, 23]);
        assert_eq!(first.particles, 3000);
        assert_eq!(first.version, env!("CARGO_PKG_VERSION"));

        // And another seed gives another.
        let other = ask(&small(test).replace("21", "22"));
        assert_ne!(first.curves, other.curves, "test {test}");
    }
}

#[test]
fn a_run_is_known_by_its_seed_alone() {
    // Two runs together are the two runs apart: the mean of both is the
    // mean of each.
    for test in OF_ONE_CELL {
        let both = ask(&format!(
            r#"{{"test": {test}, "particles": 3000, "runs": 2, "seed": 50}}"#
        ));
        let one = ask(&format!(
            r#"{{"test": {test}, "particles": 3000, "runs": 1, "seed": 50}}"#
        ));
        let other = ask(&format!(
            r#"{{"test": {test}, "particles": 3000, "runs": 1, "seed": 51}}"#
        ));
        if test == 2 {
            // In Test 2 the first run sets how many steps are taken.
            continue;
        }
        for ((both, one), other) in both.curves.iter().zip(&one.curves).zip(&other.curves) {
            for ((both, one), other) in both.points.iter().zip(&one.points).zip(&other.points) {
                assert_eq!(
                    both.measured.mean,
                    (one.measured.mean + other.measured.mean) / 2.0,
                    "test {test}"
                );
                assert_eq!(one.measured.spread, 0.0);
                assert_eq!(one.measured.runs, 1);
            }
        }
    }
}

#[test]
fn a_method_is_not_changed_by_what_is_run_beside_it() {
    for test in OF_ONE_CELL {
        let all = ask(&small(test));
        let alone = ask(&small(test).replace(
            '}',
            r#", "methods": ["hdsmc-2"], "collision_fractions": [0.3]}"#,
        ));
        assert!(!alone.curves.is_empty());
        for curve in &alone.curves {
            assert_eq!(curve.method, Method::HDsmc(2));
            if curve.collision_fraction.is_none() {
                // Along the steps: the one point that was asked for.
                let beside = all
                    .curves
                    .iter()
                    .find(|other| {
                        other.method == curve.method
                            && other.collision_fraction.is_none()
                            && other.quantity == curve.quantity
                    })
                    .unwrap();
                let point = beside.points.iter().find(|point| point.x == 0.3).unwrap();
                assert_eq!(curve.points, std::slice::from_ref(point));
            } else {
                let beside = all
                    .curves
                    .iter()
                    .find(|other| {
                        other.method == curve.method
                            && other.collision_fraction == Some(0.3)
                            && other.quantity == curve.quantity
                    })
                    .unwrap();
                assert_eq!(curve, beside, "test {test}");
            }
        }
    }
}

#[test]
fn every_method_of_a_run_starts_from_the_same_gas() {
    // At the start of Test 3 nothing has collided: every curve of a
    // quantity has the same first point, to the last digit.
    let result = ask(&small(3));
    for quantity in ["fourth", "faster"] {
        let starts: Vec<_> = result
            .curves
            .iter()
            .filter(|curve| curve.quantity.contains(quantity))
            .map(|curve| &curve.points[0].measured)
            .collect();
        assert_eq!(starts.len(), 12);
        assert!(starts.iter().all(|start| *start == starts[0]));
        assert!(starts[0].spread > 0.0);
    }
}

#[test]
fn what_is_left_out_is_what_the_test_gives() {
    let described = describe();
    assert_eq!(described.version, env!("CARGO_PKG_VERSION"));
    assert_eq!(
        described
            .tests
            .iter()
            .map(|test| test.test)
            .collect::<Vec<_>>(),
        TESTS
    );
    assert_eq!(
        TESTS,
        [
            1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19
        ]
    );
    for test in &described.tests {
        if !OF_ONE_CELL.contains(&test.test) {
            continue;
        }
        assert!(test.browser);
        // A test of one cell gives no number of a flow.
        assert!(test.request.cells.is_none() && test.request.gas.is_none());
        assert!(
            !serde_json::to_string(&test.request)
                .unwrap()
                .contains("cells")
        );
        // The request of a test with nothing left out, made small, gives
        // what the bare request made small gives.
        let mut whole = test.request.clone();
        whole.particles = Some(3000);
        whole.runs = Some(2);
        let mut bare = Request {
            test: test.test,
            ..Request::default()
        };
        bare.particles = Some(3000);
        bare.runs = Some(2);
        let result = run(&whole).unwrap();
        assert_eq!(result, run(&bare).unwrap());
        assert_eq!(result.title, test.title);
        assert_eq!(result.gas, test.gas);

        // The methods of every comparison at its three steps, in a size
        // that a page has time for.
        let request = &test.request;
        assert!((10_000..=100_000).contains(&request.particles.unwrap()));
        if test.test != 14 {
            assert_eq!(
                request.methods.as_deref(),
                Some(
                    &[
                        Method::Bird,
                        Method::Nanbu,
                        Method::HDsmc(2),
                        Method::HDsmc(3)
                    ][..]
                )
            );
            assert_eq!(
                request.collision_fractions.as_deref(),
                Some(&[0.1, 0.3, 0.5][..])
            );
        }
    }
}

#[test]
fn a_request_that_cannot_be_run_is_refused_with_the_reason() {
    let reasons = [
        (r#"{"test": 20}"#, "there is no test 20 to run"),
        (r#"{"test": 0}"#, "there is no test 0 to run"),
        (r#"{}"#, "there is no test 0 to run"),
        (r#"{"test": 1, "particles": 99}"#, "the particles must be"),
        (
            r#"{"test": 1, "particles": 10000001}"#,
            "the particles must be",
        ),
        (r#"{"test": 1, "runs": 0}"#, "the runs must be"),
        (
            r#"{"test": 1, "seed": 9007199254740992}"#,
            "the seed must be",
        ),
        (
            r#"{"test": 1, "seed": 9007199254740990, "runs": 8}"#,
            "the seed must be",
        ),
        (
            r#"{"test": 1, "collision_fractions": []}"#,
            "needs a method",
        ),
        (r#"{"test": 1, "methods": []}"#, "needs a method"),
        (
            r#"{"test": 1, "collision_fractions": [0]}"#,
            "is not a collision fraction",
        ),
        (
            r#"{"test": 1, "collision_fractions": [21]}"#,
            "is not a collision fraction",
        ),
        (
            r#"{"test": 1, "collision_fractions": [0.2, 0.2]}"#,
            "given twice",
        ),
        (r#"{"test": 1, "methods": ["bird", "bird"]}"#, "given twice"),
        (r#"{"test": 1, "time": 0}"#, "the time must be"),
        (r#"{"test": 1, "time": 1001}"#, "the time must be"),
        (r#"{"test": 1, "beam_share": 0}"#, "the share of the beam"),
        (r#"{"test": 1, "beam_share": 0.6}"#, "the share of the beam"),
        (r#"{"test": 1, "beam_speed": 0}"#, "the speed of the beam"),
        (r#"{"test": 1, "beam_speed": 21}"#, "the speed of the beam"),
        (r#"{"test": 1, "methods": ["dsmc"]}"#, "is not a method"),
        (r#"{"test": 1, "methods": ["hdsmc-0"]}"#, "is not a method"),
        (r#"{"test": 1, "methods": ["hdsmc-9"]}"#, "is not a method"),
        (r#"{"test": 1, "particle": 5000}"#, "unknown field"),
        (r#"{"test": -1}"#, "invalid value"),
        (r#"{"test": 1, "runs": 1.5}"#, "invalid type"),
    ];
    for (json, reason) in reasons {
        let why = refused(json);
        assert!(why.contains(reason), "{json}: {why}");
        // As JSON it is the same refusal, and nothing else.
        let answer: serde_json::Value = serde_json::from_str(&run_json(json)).unwrap();
        let said = answer["error"].as_str().unwrap_or_else(|| panic!("{json}"));
        assert!(said.contains(reason), "{json}: {said}");
        assert_eq!(answer.as_object().unwrap().len(), 1);
    }

    // The largest and the smallest that are taken.
    assert!(run(&request(r#"{"test": 14, "particles": 100, "runs": 1}"#)).is_ok());
    assert!(
        run(&request(
            r#"{"test": 14, "particles": 1000, "runs": 2, "seed": 9007199254740990}"#
        ))
        .is_ok()
    );
}

#[test]
fn a_method_takes_the_steps_that_it_can_and_no_others() {
    let result = ask(r#"{"test": 1, "particles": 2000, "runs": 1, "time": 4,
            "methods": ["nanbu", "hdsmc-1", "hdsmc-3", "hdsmc-8", "bird", "exact-weights"],
            "collision_fractions": [0.2, 0.5, 1, 2]}"#);
    let taken = |method: Method| -> Vec<f64> {
        result
            .curves
            .iter()
            .filter(|curve| curve.method == method)
            .map(|curve| curve.collision_fraction.unwrap())
            .collect()
    };
    assert_eq!(taken(Method::Nanbu), [0.2, 0.5, 1.0]);
    assert_eq!(taken(Method::HDsmc(1)), [0.2, 0.5, 1.0]);
    assert_eq!(taken(Method::HDsmc(3)), [0.2, 0.5]);
    assert_eq!(taken(Method::HDsmc(8)), [0.2]);
    assert_eq!(taken(Method::Bird), [0.2, 0.5, 1.0, 2.0]);
    assert_eq!(taken(Method::ExactWeights), [0.2, 0.5, 1.0, 2.0]);

    // A request that leaves no method a step to take gives no curve, and
    // is not an error.
    let none = ask(
        r#"{"test": 1, "particles": 2000, "runs": 1, "methods": ["hdsmc-3"], "collision_fractions": [0.9]}"#,
    );
    assert!(none.curves.is_empty());
    assert!(none.cells_large_enough);
}

#[test]
fn the_methods_are_written_as_they_are_read() {
    let mut methods = vec![
        Method::Bird,
        Method::Nanbu,
        Method::ExactWeights,
        Method::BirdInBatches,
    ];
    methods.extend((1..=HIGHEST_ORDER).map(Method::HDsmc));
    methods.extend((1..=HIGHEST_ORDER).map(Method::TimeRelaxed));
    for method in methods {
        let word = method.to_string();
        assert_eq!(word.parse::<Method>(), Ok(method));
        assert_eq!(
            serde_json::to_string(&method).unwrap(),
            format!("\"{word}\"")
        );
        assert_eq!(
            serde_json::from_str::<Method>(&format!("\"{word}\"")).unwrap(),
            method
        );
        assert!(!method.label().is_empty());
        // What a method leaves of a quantity in no time is all of it,
        // and it takes its own longest step and nothing longer.
        assert_eq!(method.leaves(0.0), 1.0);
        match method.longest_step() {
            Some(longest) => {
                assert!(method.takes(longest));
                assert!(!method.takes(longest * 1.001));
            }
            None => assert!(method.takes(20.0)),
        }
    }
    assert_eq!(Method::HDsmc(2).to_string(), "hdsmc-2");
    assert_eq!(Method::HDsmc(2).label(), "H-DSMC of the second order");
    assert_eq!(Method::HDsmc(2).longest_step(), Some(2.0 / 3.0));
    assert_eq!(Method::HDsmc(3).longest_step(), Some(0.5));
    assert_eq!(Method::Nanbu.longest_step(), Some(1.0));
    assert_eq!(Method::Nanbu.order(), Some(1));
    assert_eq!(Method::Bird.order(), None);
    assert_eq!(Method::BirdInBatches.to_string(), "bird-in-batches");
    assert_eq!(Method::BirdInBatches.order(), None);
    assert_eq!(Method::HDsmc(2).leaves(0.5), 0.625);
    assert_eq!(Method::Bird.leaves(0.5), hdsmc::math::exp(-0.5));
    // The time relaxed method: its word, and what it leaves of a stress,
    // which relaxes at half the collision rate, at ζ = 0.5.
    assert_eq!(Method::TimeRelaxed(2).to_string(), "trmc-2");
    assert_eq!(
        Method::TimeRelaxed(2).label(),
        "The time relaxed method of the second order"
    );
    assert_eq!(Method::TimeRelaxed(2).order(), Some(2));
    assert_eq!(Method::TimeRelaxed(2).longest_step(), None);
    let collided = 1.0 - (-0.5_f64).exp();
    assert!(
        (Method::TimeRelaxed(1).leaves_at(0.25, 0.5) - (1.0 - collided) * (1.0 + collided / 2.0))
            .abs()
            < 1e-15
    );
    // Of the particles that have not collided it leaves e^{-ζ}.
    assert!((Method::TimeRelaxed(3).leaves(0.5) - (-0.5_f64).exp()).abs() < 1e-15);
    // For the others the collision fraction changes nothing.
    assert_eq!(Method::HDsmc(2).leaves_at(0.5, 0.2), 0.625);
    assert_eq!(Method::Bird.leaves_at(0.5, 3.0), Method::Bird.leaves(0.5));
    for word in [
        "Bird",
        "hdsmc",
        "hdsmc-",
        "hdsmc-2.0",
        "hdsmc--1",
        " nanbu",
        "",
    ] {
        assert!(word.parse::<Method>().is_err(), "{word:?}");
    }
}

#[test]
fn a_result_is_read_back_as_it_was_written() {
    for test in OF_ONE_CELL {
        let json = run_json(&small(test));
        let answer: serde_json::Value = serde_json::from_str(&json).unwrap();
        let read: TestResult = serde_json::from_value(answer["ok"].clone()).unwrap();
        assert_eq!(read, ask(&small(test)), "test {test}");
        // Nothing in a result is a number that JSON cannot write.
        assert!(!json.contains("null,\"spread\"") && !json.contains("NaN"));
        assert!(json.starts_with(&format!(r#"{{"ok":{{"test":{test},"#)));
    }
}

#[test]
fn a_cell_too_small_for_its_steps_is_said_to_be() {
    // The exact weights at a step of three mean collision times have some
    // hundreds of groups, and a thousand particles are too few for them.
    let result = ask(r#"{"test": 14, "particles": 1000, "runs": 50,
            "methods": ["exact-weights", "bird"], "collision_fractions": [3]}"#);
    assert!(!result.cells_large_enough);
    let exact_weights = &result.curves[0];
    assert_eq!(exact_weights.method, Method::ExactWeights);
    assert!(!exact_weights.counted.cells_large_enough);
    assert!(exact_weights.counted.in_a_thousand > 1.0);
    assert!(result.curves[1].counted.cells_large_enough);
    assert_eq!(result.curves[1].counted.in_a_thousand, 0.0);
    let said: Vec<_> = result
        .notes
        .iter()
        .filter(|note| note.contains("too small"))
        .collect();
    assert_eq!(said.len(), 1);
    assert!(said[0].starts_with("The exact weights: the cell was too small"));

    // In the cell of the test as it stands they are not.
    let large = ask(r#"{"test": 14, "runs": 2, "methods": ["exact-weights"]}"#);
    assert!(large.cells_large_enough);
    assert!(large.notes.iter().all(|note| !note.contains("too small")));
}

#[test]
fn a_number_is_read_as_it_was_written() {
    // Seventeen digits, as a page writes two thirds and as a result
    // writes its own numbers.
    for written in [
        "0.6666666666666666",
        "0.015555555555555585",
        "0.9048374180359596",
    ] {
        let read = request(&format!(
            r#"{{"test": 14, "collision_fractions": [{written}]}}"#
        ));
        let number = read.collision_fractions.unwrap()[0];
        assert_eq!(number, written.parse::<f64>().unwrap());
        assert_eq!(number.to_string(), written);
    }
}
