//! The checks on the two tests beyond the article that step 9 of the
//! build plan adds: Test 16, the exact weights in a flow, and Test 17,
//! the time relaxed Monte Carlo method beside H-DSMC. Each in runs of a
//! few seconds: the full runs are made ahead of time.

use hdsmc_tests::result::{Curve, Point};
use hdsmc_tests::{Method, Request, TestResult, describe, run};

fn request(json: &str) -> Request {
    serde_json::from_str(json).expect("a request that can be read")
}

fn ask(json: &str) -> TestResult {
    run(&request(json)).expect("a test that runs")
}

fn refused(json: &str) -> String {
    run(&request(json)).expect_err("a request that is refused")
}

fn curve<'a>(result: &'a TestResult, method: &str, quantity: &str) -> &'a Curve {
    let method: Method = method.parse().unwrap();
    result
        .curves
        .iter()
        .find(|curve| curve.method == method && curve.quantity.starts_with(quantity))
        .unwrap_or_else(|| panic!("no curve of {method} of {quantity}"))
}

fn at(curve: &Curve, x: f64) -> &Point {
    curve
        .points
        .iter()
        .find(|point| point.x == x)
        .unwrap_or_else(|| panic!("no point of {} at {x}", curve.method))
}

/// The ratio of two measurements of a result, and how far it may be off.
fn ratio(above: &Point, below: &Point) -> (f64, f64) {
    let ratio = above.measured.mean / below.measured.mean;
    let error = ratio
        * ((above.measured.error / above.measured.mean).powi(2)
            + (below.measured.error / below.measured.mean).powi(2))
        .sqrt();
    (ratio, error)
}

/// A sheared gas in a narrow gap of wide cells, to be quick, with 2000
/// particles in a cell, as the exact weights need at a long step.
const SHEARED: &str = r#""length": 20, "cells": 10, "particles": 20000, "wall_speed": 1.0,
    "settle": 150, "time": 500, "short_step": 0, "wave_runs": 0"#;

#[test]
fn test_16_the_exact_weights_have_the_viscosity_of_birds_scheme_at_a_long_step() {
    let asked = format!(
        r#"{SHEARED}, "runs": 8, "methods": ["bird", "exact-weights"],
           "collision_fractions": [0.5, 2.0]"#
    );
    let result = ask(&format!(r#"{{"test": 16, {asked}}}"#));
    assert_eq!(result.test, 16);
    assert_eq!(
        result.title,
        "The exact weights in a flow: viscosity: a gas sheared between two walls"
    );
    assert_eq!(result.parameters["like_test"], 5.0);
    assert!(result.notes[0].starts_with("This is the flow of Test 5"));
    assert!(result.cells_large_enough, "{:?}", result.notes);

    // It is the run of Test 5, by the code of Test 5.
    let of_test_5 = ask(&format!(r#"{{"test": 5, {asked}}}"#));
    assert_eq!(result.curves, of_test_5.curves);
    assert_eq!(result.lines, of_test_5.lines);
    assert_eq!(result.notes[1..], of_test_5.notes[..]);

    let bird = curve(&result, "bird", "the viscosity, over");
    let exact = curve(&result, "exact-weights", "the viscosity, over");
    for zeta in [0.5, 2.0] {
        // The two are to give the same: both leave e^{-x} of a stress.
        let (of_bird, of_exact) = (at(bird, zeta), at(exact, zeta));
        assert_eq!(of_bird.predicted, of_exact.predicted);
        let (measured, error) = ratio(of_exact, of_bird);
        assert!(
            (measured - 1.0).abs() < 4.0 * error && error < 0.012,
            "at {zeta}: {measured} ± {error}"
        );
    }
    // And a step of two mean collision times makes the gas a twelfth
    // more viscous, whichever of the two makes its collisions.
    assert!((at(bird, 2.0).predicted.unwrap() - 1.0820).abs() < 1e-4);
    for of in [bird, exact] {
        let (measured, error) = ratio(at(of, 2.0), at(of, 0.5));
        assert!(
            (measured - 1.0820 / 1.0052).abs() < 4.0 * error && measured - 1.0 > 4.0 * error,
            "{}: {measured} ± {error}",
            of.method
        );
    }
    // The exact weights have their groups, and count a little.
    assert!(exact.counted.in_a_thousand > 0.0 && exact.counted.in_a_thousand < 1.0);
    assert_eq!(bird.counted.in_a_thousand, 0.0);
}

#[test]
fn test_16_runs_the_flow_between_cylinders_of_the_test_it_is_like() {
    let small = r#""particles": 6000, "cells": 30, "runs": 2, "time": 60, "settle": 30,
                   "wall_speeds": [1.5], "collision_fractions": [0.3],
                   "methods": ["bird", "exact-weights"]"#;
    let result = ask(&format!(r#"{{"test": 16, "like_test": 9, {small}}}"#));
    assert_eq!(result.test, 16);
    assert_eq!(
        result.title,
        "The exact weights in a flow: the torque between two cylinders"
    );
    assert_eq!(result.parameters["like_test"], 9.0);
    assert_eq!(result.gas, "variable hard spheres");
    assert_eq!(
        result.curves,
        ask(&format!(r#"{{"test": 9, {small}}}"#)).curves
    );
    assert!(
        result
            .curves
            .iter()
            .any(|curve| curve.method == Method::ExactWeights)
    );

    let small = r#""particles": 8000, "cells": 10, "layers": 10, "runs": 2, "time": 80,
                   "wall_speeds": [2.3], "methods": ["exact-weights"], "short_step": 0"#;
    let result = ask(&format!(r#"{{"test": 16, "like_test": 11, {small}}}"#));
    assert_eq!(
        result.title,
        "The exact weights in a flow: vortices between two cylinders"
    );
    assert_eq!(result.parameters["like_test"], 11.0);
    assert_eq!(
        result.curves,
        ask(&format!(r#"{{"test": 11, {small}}}"#)).curves
    );
}

#[test]
fn the_two_tests_are_described_and_refuse_what_they_cannot_run() {
    let described = describe();
    let of = |test: u32| {
        described
            .tests
            .iter()
            .find(|described| described.test == test)
            .unwrap()
    };
    let sixteen = of(16);
    assert_eq!(sixteen.title, "The exact weights in a flow");
    assert!(!sixteen.browser);
    assert_eq!(sixteen.request.like_test, Some(5));
    assert_eq!(sixteen.request.particles, Some(400_000));
    assert_eq!(
        sixteen.request.collision_fractions.as_deref(),
        Some(&[0.1, 0.3, 0.5, 1.0, 2.0][..])
    );
    assert_eq!(
        sixteen.request.methods.as_deref(),
        Some(
            &[
                Method::Bird,
                Method::Nanbu,
                Method::HDsmc(2),
                Method::HDsmc(3),
                Method::ExactWeights
            ][..]
        )
    );
    let seventeen = of(17);
    assert_eq!(
        seventeen.title,
        "The time relaxed Monte Carlo method beside H-DSMC"
    );
    assert!(!seventeen.browser);
    assert_eq!(seventeen.request.like_test, Some(3));
    assert_eq!(seventeen.request.time, Some(5.0));
    assert_eq!(
        seventeen.request.collision_fractions.as_deref(),
        Some(&[0.1, 0.25, 0.5, 1.0, 2.5, 5.0][..])
    );
    let methods = seventeen.request.methods.clone().unwrap();
    assert_eq!(methods.len(), 8);
    assert_eq!(methods[4], Method::ExactWeights);
    assert_eq!(methods[5..], [1, 2, 3].map(Method::TimeRelaxed));
    // A request is written with the test that it is like, and read.
    let written = serde_json::to_string(&seventeen.request).unwrap();
    assert!(written.contains(r#""like_test":3"#) && written.contains(r#""trmc-3""#));
    assert_eq!(request(&written), seventeen.request);

    assert_eq!(
        refused(r#"{"test": 16, "like_test": 6}"#),
        "Test 16 runs the flow of Test 5, 9 or 11, and not of Test 6"
    );
    assert_eq!(
        refused(r#"{"test": 17, "like_test": 9}"#),
        "Test 17 makes the run of Test 3 or of Test 5, and not of Test 9"
    );
    assert_eq!(
        refused(r#"{"test": 17, "collision_fractions": [0.3]}"#),
        "the time, 5, is not a whole number of steps of 0.3"
    );
    // The time relaxed method is of the tests whose prediction is made
    // for it, and of one gas.
    for test in [2, 4, 6, 7, 8, 9, 10, 11, 12, 13, 15, 16] {
        assert_eq!(
            refused(&format!(r#"{{"test": {test}, "methods": ["trmc-2"]}}"#)),
            format!(
                "Test {test} does not take the time relaxed method: Tests [1, 3, 5, 14, 17] do"
            )
        );
    }
    assert!(
        serde_json::from_str::<Request>(r#"{"test": 17, "methods": ["trmc-9"]}"#)
            .unwrap_err()
            .to_string()
            .contains("trmc-1 to trmc-8")
    );
}

#[test]
fn test_17_the_time_relaxed_method_comes_to_rest_too_soon_and_makes_fewer_collisions() {
    let result = ask(r#"{"test": 17, "particles": 200000, "runs": 8,
            "methods": ["bird", "nanbu", "hdsmc-2", "exact-weights", "trmc-1", "trmc-2"],
            "collision_fractions": [0.5, 2.5]}"#);
    assert_eq!(result.test, 17);
    assert_eq!(
        result.title,
        "The time relaxed Monte Carlo method beside H-DSMC"
    );
    assert_eq!(result.parameters["like_test"], 3.0);
    assert_eq!(result.parameters["time"], 5.0);
    assert!(result.cells_large_enough, "{:?}", result.notes);
    // Four quantities of six methods.
    assert_eq!(result.curves.len(), 24);

    let fourth = "the fourth moment of the speed";
    let exact = at(curve(&result, "bird", fourth), 0.5).exact;
    assert!((exact - 14.5467).abs() < 1e-4);
    for (method, steps) in [
        ("bird", &[0.5, 2.5][..]),
        ("nanbu", &[0.5]),
        ("hdsmc-2", &[0.5]),
        ("exact-weights", &[0.5, 2.5]),
        ("trmc-1", &[0.5, 2.5]),
        ("trmc-2", &[0.5, 2.5]),
    ] {
        let of = curve(&result, method, fourth);
        assert_eq!(of.points.len(), steps.len(), "{method}");
        for &zeta in steps {
            let point = at(of, zeta);
            let predicted = point.predicted.unwrap();
            assert!(
                (point.measured.mean - predicted).abs() < 4.5 * point.measured.error
                    && point.measured.error < 0.02,
                "{method} at {zeta}: {:?}, {predicted} predicted",
                point.measured
            );
        }
    }
    // Bird's scheme and the exact weights are to give the exact answer.
    for method in ["bird", "exact-weights"] {
        let predicted = at(curve(&result, method, fourth), 2.5).predicted.unwrap();
        assert!((predicted - exact).abs() < 1e-12);
    }
    // The time relaxed method is nearer equilibrium than the gas is: by
    // more at the longer step, and by less at the second order.
    let off = |method: &str, zeta: f64| at(curve(&result, method, fourth), zeta).off.clone();
    for method in ["trmc-1", "trmc-2"] {
        for zeta in [0.5, 2.5] {
            let off = off(method, zeta);
            assert!(off.mean > 6.0 * off.error, "{method} at {zeta}: {off:?}");
        }
        assert!(off(method, 2.5).mean > off(method, 0.5).mean + 0.05);
    }
    assert!(off("trmc-1", 0.5).mean > off("trmc-2", 0.5).mean + 0.05);
    // At the step that both take, H-DSMC of the second order is nearer
    // than the time relaxed method of the second order.
    assert!(off("hdsmc-2", 0.5).mean.abs() < 0.03);
    assert!(off("trmc-2", 0.5).mean > 0.08);

    // What the steps cost.
    let pairs = "the pairs put to the acceptance test";
    let replaced = "the particles replaced";
    for method in ["bird", "nanbu", "hdsmc-2", "exact-weights"] {
        for point in &curve(&result, method, pairs).points {
            assert!((point.measured.mean - 0.5).abs() < 2e-3, "{method}");
        }
        let of = curve(&result, method, replaced);
        assert!(of.points.iter().all(|point| point.measured.mean == 0.0));
        assert_eq!(of.counted.replaced, 0);
        // What was not counted is not written.
        assert!(
            !serde_json::to_string(&of.counted)
                .unwrap()
                .contains("replaced")
        );
    }
    for method in ["trmc-1", "trmc-2"] {
        for quantity in [pairs, replaced] {
            for point in &curve(&result, method, quantity).points {
                let predicted = point.predicted.unwrap();
                assert!(
                    (point.measured.mean - predicted).abs() < 2e-3 * predicted.max(0.05),
                    "{method}, {quantity} at {}: {} measured, {predicted} predicted",
                    point.x,
                    point.measured.mean
                );
            }
        }
        // Fewer pairs than half a pair for each particle, and far fewer
        // at the long step.
        let of = curve(&result, method, pairs);
        assert!(at(of, 0.5).measured.mean < 0.4);
        assert!(at(of, 2.5).measured.mean < 0.04);
        assert!(of.counted.replaced > 0);
        assert!(
            serde_json::to_string(&of.counted)
                .unwrap()
                .contains("replaced")
        );
    }
    // The first order at ζ = 0.5: A₁/2 pairs a step, and τ² replaced.
    let collided = 1.0 - (-0.5_f64).exp();
    let of_the_first = at(curve(&result, "trmc-1", pairs), 0.5).predicted.unwrap();
    assert!((of_the_first - (1.0 - collided) * collided / 2.0 / 0.5).abs() < 1e-12);
    let of_the_first = at(curve(&result, "trmc-1", replaced), 0.5)
        .predicted
        .unwrap();
    assert!((of_the_first - collided * collided / 0.5).abs() < 1e-12);
}

#[test]
fn test_17_the_time_relaxed_method_has_the_viscosity_of_its_step_between_two_planes() {
    // The first order at ζ = 0.5 leaves (1 - τ)(1 + τ/2) = 0.726 of a
    // stress where the collision equation leaves 0.779, and its gas is a
    // fifth less viscous than it should be. In cells of 500 particles the
    // particles that it replaces keep one part in 500 of the stress
    // besides, with their momentum, which is counted in what it is to
    // give: 0.7936 of the viscosity of the theory and not 0.7869.
    //
    // The gap is narrow and sheared fast, to be quick, and two things
    // that Test 5 says are the same in every run are not the same for a
    // gas a fifth less viscous. The width of the cells adds the same
    // viscosity to every gas, which is more of the less viscous one. And
    // a gas sheared this fast is less viscous by 3.111 times the square
    // of the rate of shear in relaxation times of its stress, which are
    // shorter in the less viscous gas. Together they raise the ratio of
    // the two by one part in a hundred, and are put in below.
    let result = ask(
        r#"{"test": 17, "like_test": 5, "length": 20, "cells": 40, "particles": 20000,
            "wall_speed": 1.0, "settle": 150, "time": 600, "short_step": 0, "runs": 8,
            "methods": ["bird", "trmc-1"], "collision_fractions": [0.5]}"#,
    );
    assert_eq!(result.test, 17);
    assert_eq!(
        result.title,
        "The time relaxed Monte Carlo method beside H-DSMC: the viscosity of a gas sheared \
         between two walls"
    );
    assert_eq!(result.parameters["like_test"], 5.0);
    assert!(result.notes[0].starts_with("This is the sheared gas of Test 5"));
    assert!(result.cells_large_enough, "{:?}", result.notes);
    let bird = &curve(&result, "bird", "the viscosity, over").points[0];
    let relaxed = curve(&result, "trmc-1", "the viscosity, over");
    assert!(relaxed.counted.replaced > 0);
    let relaxed = &relaxed.points[0];
    let (measured, error) = ratio(relaxed, bird);
    let predicted = relaxed.predicted.unwrap() / bird.predicted.unwrap();
    assert_eq!(result.parameters["particles_of_a_cell"], 500.0);
    assert!((predicted - 0.7936 / 1.0052).abs() < 1e-4, "{predicted}");
    assert!(result.notes[1].contains("one part in 500 of the stress of a cell of 500 particles"));
    let of = &result.parameters;
    let width = of["length"] / of["cells"] / of["mean_free_path"];
    let of_the_cells = 16.0 / (45.0 * std::f64::consts::PI) * width * width;
    let rate = of["rate_of_shear"] * of["time_of_the_stress"];
    let in_this_gap =
        |viscosity: f64| viscosity * (1.0 - 3.111 * (rate * viscosity).powi(2)) + of_the_cells;
    let in_this_gap =
        in_this_gap(relaxed.predicted.unwrap()) / in_this_gap(bird.predicted.unwrap());
    assert!(
        in_this_gap > 1.007 * predicted && in_this_gap < 1.013 * predicted,
        "{in_this_gap}"
    );
    assert!(
        (measured - in_this_gap).abs() < 4.0 * error && error < 0.006,
        "{measured} ± {error}, {in_this_gap} predicted"
    );
    // The line of what it is to give goes to the longest step asked.
    let line = result
        .lines
        .iter()
        .find(|line| line.method == Some(Method::TimeRelaxed(1)))
        .unwrap();
    assert_eq!(line.x.last(), Some(&0.5));
}

#[test]
fn the_tests_of_one_cell_take_the_time_relaxed_method() {
    // Test 14: the share of an anisotropy that one step leaves.
    let result = ask(
        r#"{"test": 14, "particles": 40000, "runs": 12, "methods": ["trmc-2", "hdsmc-2"],
            "collision_fractions": [0.5, 3.0]}"#,
    );
    let relaxed = &result.curves[0];
    assert_eq!(relaxed.method, Method::TimeRelaxed(2));
    assert_eq!(relaxed.label, "The time relaxed method of the second order");
    assert_eq!(relaxed.longest_step, None);
    assert_eq!(relaxed.points.len(), 2);
    for point in &relaxed.points {
        let predicted = point.predicted.unwrap();
        assert!(
            (point.measured.mean - predicted).abs() < 4.5 * point.measured.error,
            "{point:?}"
        );
        assert!(predicted < point.exact);
    }
    let collided = 1.0 - (-0.5_f64).exp();
    let predicted = (1.0 - collided) * (1.0 + collided / 2.0 + 3.0 * collided * collided / 8.0);
    assert!((relaxed.points[0].predicted.unwrap() - predicted).abs() < 1e-14);
    // It makes fewer pairs than ζ/2 for each particle.
    assert!(relaxed.points[0].pairs_for_each_particle.unwrap() < 0.2);
    assert_eq!(result.curves[1].points.len(), 1);
    // The line of the error of a step is drawn for it too.
    assert!(
        result
            .lines
            .iter()
            .any(|line| line.method == Some(Method::TimeRelaxed(2)))
    );

    // Test 3: the fourth moment along the time.
    let result = ask(
        r#"{"test": 3, "particles": 100000, "runs": 6, "methods": ["trmc-1"],
            "collision_fractions": [1.0], "time": 3}"#,
    );
    let of = curve(&result, "trmc-1", "the fourth moment");
    assert_eq!(of.points.len(), 4);
    for point in &of.points[1..] {
        let predicted = point.predicted.unwrap();
        assert!(
            (point.measured.mean - predicted).abs() < 4.5 * point.measured.error,
            "{point:?}"
        );
        assert!(predicted > point.exact + 0.1);
    }
    // And there is no formula for its share of fast particles.
    let fast = curve(&result, "trmc-1", "the share of the particles");
    assert!(fast.points.iter().all(|point| point.predicted.is_none()));

    // Test 1: the share of a beam that has not collided is e^{-ζ} a step.
    let result = ask(
        r#"{"test": 1, "particles": 40000, "runs": 4, "methods": ["trmc-2"],
            "collision_fractions": [0.5], "time": 2}"#,
    );
    for point in &result.curves[0].points {
        assert!((point.predicted.unwrap() - point.exact).abs() < 1e-12);
    }
}
