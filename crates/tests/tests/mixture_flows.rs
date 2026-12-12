//! The two flows of a mixture of argon and helium, each held to what is
//! known of it, in runs of a few seconds: the full runs are made ahead of
//! time.

use hdsmc_tests::result::{Curve, Point};
use hdsmc_tests::{Method, Request, TestResult, describe, run};

fn request(json: &str) -> Request {
    serde_json::from_str(json).expect("a request that can be read")
}

fn ask(json: &str) -> TestResult {
    run(&request(json)).expect("a test that runs")
}

fn curve<'a>(result: &'a TestResult, method: &str, quantity: &str, how: &str) -> &'a Curve {
    let method: Method = method.parse().unwrap();
    result
        .curves
        .iter()
        .find(|curve| {
            curve.method == method
                && curve.quantity.starts_with(quantity)
                && curve.quantity.ends_with(how)
        })
        .unwrap_or_else(|| panic!("no curve of {method} of {quantity}, {how}"))
}

fn errors_from(point: &Point, answer: f64) -> f64 {
    (point.measured.mean - answer) / point.measured.error
}

const STRANG: &str = "Strang's splitting";
const SHORT: &str = "at a very short step";

#[test]
fn test_13_two_gases_mix_as_the_equation_of_diffusion_says() {
    // A tube 100 long: some 30 mean free paths of helium. The equation
    // of diffusion holds to a part in a hundred or two there.
    let result = ask(
        r#"{"test": 13, "length": 100, "cells": 50, "particles": 20000, "time": 300,
            "runs": 12, "seed": 130, "methods": ["bird", "nanbu"],
            "collision_fractions": [0.5], "short_step": 0.1}"#,
    );
    assert!(result.cells_large_enough, "{:?}", result.notes);
    assert_eq!(result.gas, "argon and helium");
    // For each of the three runs the two first modes and the share of
    // argon at three times, and the diffusion coefficient.
    assert_eq!(result.curves.len(), 3 * 5 + 3);
    let coefficient = "the diffusion coefficient";

    // The gas itself, and Bird's scheme at a step of a half: the
    // diffusion coefficient of Test 7, to 3% and the scatter.
    let short = &curve(&result, "bird", coefficient, SHORT).points[0];
    let of_bird = &curve(&result, "bird", coefficient, STRANG).points[0];
    for point in [short, of_bird] {
        assert!(point.measured.error < 0.02, "{point:?}");
        assert!(
            (point.measured.mean - 1.0).abs() < 0.03 + 3.0 * point.measured.error,
            "{point:?}"
        );
        assert!(errors_from(point, point.predicted.unwrap()).abs() < 4.5);
    }
    assert_eq!(of_bird.x, 0.5);
    assert!((of_bird.predicted.unwrap() - 1.0055).abs() < 1e-3);

    // Nanbu's scheme at a step of a half diffuses an eighth too slowly:
    // the error of its step, which is largest in the argon.
    let of_nanbu = &curve(&result, "nanbu", coefficient, STRANG).points[0];
    assert!((of_nanbu.predicted.unwrap() - 0.874).abs() < 2e-3);
    assert!(errors_from(of_nanbu, of_nanbu.predicted.unwrap()).abs() < 4.5);
    assert!(errors_from(of_nanbu, 1.0) < -6.0, "{of_nanbu:?}");

    // The first mode starts at 2/π and decays, and the method follows
    // the run at a very short step, moved by what its step changes.
    let mode = "the first mode of the share of argon";
    for method in ["bird", "nanbu"] {
        let points = &curve(&result, method, mode, STRANG).points;
        assert_eq!(points.len(), 41);
        assert_eq!(points[0].x, 0.0);
        assert!((points[0].measured.mean - 2.0 / std::f64::consts::PI).abs() < 1e-3);
        assert!(points[40].measured.mean < 0.3 * points[0].measured.mean);
        // The run at a very short step has its own scatter, as large.
        let reference = &curve(&result, "bird", mode, SHORT).points;
        for (point, of_the_reference) in points.iter().zip(reference).skip(1) {
            let error = point.measured.error.hypot(of_the_reference.measured.error);
            assert!(
                (point.measured.mean - point.predicted.unwrap()).abs() < 5.0 * error + 1e-3,
                "{method} at {}: {point:?}",
                point.x
            );
        }
    }
    // Nanbu's scheme is behind the gas by the end: more is left of its
    // first mode.
    let last = |method: &str, how: &str| curve(&result, method, mode, how).points[40].clone();
    assert!(
        last("nanbu", STRANG).measured.mean
            > last("bird", SHORT).measured.mean + 5.0 * last("nanbu", STRANG).measured.error
    );

    // The gas swings: early in the run the number density has a first
    // mode of some parts in a hundred, towards the argon.
    let level = &curve(
        &result,
        "bird",
        "the first mode of the number density",
        SHORT,
    )
    .points;
    let largest = level
        .iter()
        .map(|point| point.measured.mean)
        .fold(0.0, f64::max);
    assert!(largest > 0.02 && largest < 0.1, "{largest}");

    // The share of argon along the tube: from argon to helium, and by
    // the end what the equation says, to 0.03 and the scatter.
    let share = &curve(&result, "bird", "the share of argon at the end", SHORT).points;
    assert_eq!(share.len(), 40);
    assert!(share[0].measured.mean > share[39].measured.mean + 0.1);
    for point in share {
        assert!(
            (point.measured.mean - point.exact).abs() < 0.03 + 4.0 * point.measured.error,
            "{point:?}"
        );
    }
}

#[test]
fn test_12_a_mixture_is_spun_up_and_ends_as_the_law_of_a_centrifuge_says() {
    // A cylinder of the radius 15, some four mean free paths of helium:
    // small enough for seconds, and the final state is the same in any.
    let result = ask(
        r#"{"test": 12, "radii": [0, 15], "cells": 30, "particles": 40000, "time": 240,
            "runs": 6, "seed": 120, "methods": ["bird", "nanbu"],
            "collision_fractions": [0.5], "short_step": 0.15}"#,
    );
    assert!(result.cells_large_enough, "{:?}", result.notes);
    // For each of the three runs: the two curves along the run, the
    // density and the turning of each gas at the end, and the two times.
    assert_eq!(result.curves.len(), 3 * (2 + 4) + 3 * 2);
    assert!((result.parameters["exponent_of_argon"] - 0.9089).abs() < 1e-3);
    assert!((result.parameters["density_at_the_wall_in_the_end"] - 1.2843).abs() < 1e-3);

    for (method, how) in [("bird", SHORT), ("bird", STRANG), ("nanbu", STRANG)] {
        // By the end the gas turns with the cylinder, and the gases are
        // as far apart as the final state has them.
        let turned = &curve(&result, method, "the angular momentum", how).points;
        let apart = &curve(&result, method, "how far the two gases", how).points;
        assert_eq!(turned.len(), 81);
        assert!(turned[0].measured.mean.abs() < 0.01);
        let end = |points: &[Point]| {
            points[70..]
                .iter()
                .map(|point| point.measured.mean)
                .sum::<f64>()
                / 11.0
        };
        assert!(
            (end(turned) - 1.0).abs() < 0.01,
            "{method}: {}",
            end(turned)
        );
        assert!((end(apart) - 1.0).abs() < 0.08, "{method}: {}", end(apart));

        // The final state: argon far denser at the wall than at the
        // axis, helium hardly, each by the law of a centrifuge.
        for gas in ["argon", "helium"] {
            let density = result
                .curves
                .iter()
                .find(|curve| {
                    curve.method == method.parse().unwrap()
                        && curve.quantity.starts_with("the number density at the end")
                        && curve.quantity.contains(gas)
                        && curve.quantity.ends_with(how)
                })
                .unwrap();
            let points = &density.points;
            assert_eq!(points.len(), 15);
            for point in &points[3..] {
                assert!(
                    (point.measured.mean - point.exact).abs()
                        < 0.03 * point.exact + 4.0 * point.measured.error,
                    "{method}, {gas} at {}: {point:?}",
                    point.x
                );
            }
            let (inner, outer) = (points[3].measured.mean, points[14].measured.mean);
            if gas == "argon" {
                assert!(outer > 1.8 * inner, "{inner} {outer}");
            } else {
                assert!(outer < 1.2 * inner && outer > inner, "{inner} {outer}");
            }
        }
    }

    // The spin-up takes less time than the separation, and Nanbu's
    // scheme, whose gas is less viscous and diffuses less, takes longer
    // over both than Bird's.
    let time = |method: &str, of: &str, how: &str| {
        curve(&result, method, &format!("the time of the {of}"), how).points[0].clone()
    };
    let (spin_up, separation) = (
        time("bird", "spin-up", SHORT),
        time("bird", "separation", SHORT),
    );
    assert!(spin_up.measured.mean > 5.0 && separation.measured.mean > 1.5 * spin_up.measured.mean);
    assert!(spin_up.predicted.is_none());
    // The equations of a slow rotation give the times roughly.
    assert!(
        (spin_up.exact / spin_up.measured.mean - 1.0).abs() < 0.4,
        "{spin_up:?}"
    );
    for of in ["spin-up", "separation"] {
        let (of_bird, of_nanbu) = (time("bird", of, STRANG), time("nanbu", of, STRANG));
        assert!(of_nanbu.predicted.unwrap() > 1.02 * of_bird.predicted.unwrap());
        for point in [&of_bird, &of_nanbu] {
            let error = point
                .measured
                .error
                .hypot(time("bird", of, SHORT).measured.error);
            assert!(
                (point.measured.mean - point.predicted.unwrap()).abs() < 5.0 * error,
                "{of}: {point:?}"
            );
        }
    }
}

#[test]
fn the_flows_of_the_mixture_are_asked_for_as_they_are_described() {
    let described = describe();
    for (test, title) in [(12, "A mixture spun up"), (13, "Two gases left to mix")] {
        let of = described.tests.iter().find(|of| of.test == test).unwrap();
        assert_eq!(of.title, title);
        assert_eq!(of.gas, "argon and helium");
        assert!(!of.browser);
        // The request that is described is the one that is run when
        // nothing is asked for.
        let asked: Request = serde_json::from_str(&format!(r#"{{"test": {test}}}"#)).unwrap();
        assert_ne!(of.request, asked);
        assert_eq!(of.request.test, test);
    }
    // The cylinder of Test 12 is filled to its axis.
    let refused = run(&request(r#"{"test": 12, "radii": [1, 15]}"#)).unwrap_err();
    assert!(refused.contains("filled to its axis"), "{refused}");
    // The gas of both is the mixture, and no other.
    for test in [12, 13] {
        let refused = run(&request(&format!(
            r#"{{"test": {test}, "gas": "hard-spheres"}}"#
        )))
        .unwrap_err();
        assert!(refused.contains("argon and helium"), "{refused}");
    }
    // And a step that no method takes is said to be.
    let refused = run(&request(
        r#"{"test": 13, "methods": ["hdsmc-3"], "collision_fractions": [0.5], "short_step": 0}"#,
    ))
    .unwrap_err();
    assert!(refused.contains("no method takes a step"), "{refused}");
}
