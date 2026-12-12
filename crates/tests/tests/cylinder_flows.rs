//! The tests of a gas between two cylinders, each held to what is known
//! of it, in runs of a few seconds: the full runs are made ahead of time.

use hdsmc_tests::flow::Gas;
use hdsmc_tests::result::{Curve, Point};
use hdsmc_tests::test_9::{Fluid, flow_between_cylinders};
use hdsmc_tests::{Method, Request, TestResult, describe, run, warnings};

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

fn curve<'a>(result: &'a TestResult, method: &str, quantity: &str) -> &'a Curve {
    let method: Method = method.parse().unwrap();
    result
        .curves
        .iter()
        .find(|curve| curve.method == method && curve.quantity.starts_with(quantity))
        .unwrap_or_else(|| panic!("no curve of {method} of {quantity}"))
}

fn line<'a>(result: &'a TestResult, name: &str) -> &'a [f64] {
    &result
        .lines
        .iter()
        .find(|line| line.name.starts_with(name))
        .unwrap_or_else(|| panic!("no line of {name}"))
        .y
}

/// Cylinders a fifth of the size of those of the test, with a gap 12.5
/// mean free paths wide.
const SMALL: &str = r#""radii": [80, 100], "cells": 50, "particles": 25000"#;

#[test]
fn test_9_the_torque_is_that_of_the_viscosity_of_the_step() {
    let result = ask(&format!(
        r#"{{"test": 9, {SMALL}, "settle": 100, "time": 300, "runs": 4, "methods": ["nanbu"],
            "collision_fractions": [0.5], "short_step": 0.1, "wall_speeds": [1.2]}}"#
    ));
    assert!(result.cells_large_enough, "{:?}", result.notes);
    assert_eq!(result.curves.len(), 2);
    let short: &Point = &curve(&result, "bird", "the torque").points[0];
    let nanbu: &Point = &curve(&result, "nanbu", "the torque").points[0];
    assert_eq!((short.x, nanbu.x), (1.2, 1.2));

    // The run at a very short step has the torque that the viscosity, the
    // heat conduction, the slip and the jump predict: more than a slow
    // flow that slips, since the gas is heated. The gap is narrow, to be
    // quick, and the prediction is for a wide one, so it is held loosely.
    let slow = result.parameters["torque_with_slip"];
    assert!(short.exact > 1.02 * slow && short.exact < 1.1 * slow);
    assert!(
        (short.measured.mean / short.exact - 1.0).abs() < 0.03,
        "{short:?}"
    );
    assert!(short.measured.error < 0.006, "{short:?}");
    assert!((short.predicted.unwrap() / short.exact - 1.0).abs() < 1e-3);

    // Nanbu's scheme at ζ = 0.5 has a gas that is 8% less viscous, and is
    // set against the run at a very short step.
    let predicted = nanbu.predicted.unwrap();
    let less = 1.0 - predicted / short.measured.mean;
    assert!((0.05..0.08).contains(&less), "{less}");
    let scatter = (nanbu.measured.error.powi(2) + short.measured.error.powi(2)).sqrt();
    assert!(
        (nanbu.measured.mean - predicted).abs() < 4.0 * scatter && scatter < 0.008,
        "{nanbu:?}, {scatter}"
    );
    assert!(
        result
            .notes
            .iter()
            .any(|note| note.contains("set from the run at a very short step"))
    );

    // The gas between the cylinders is as the equations have it: it slips
    // at both walls, is hottest inside the gap and densest at the outer
    // cylinder.
    let velocity = line(&result, "the velocity of the gas around the axis");
    let predicted = line(&result, "the velocity that the viscosity predicts");
    assert!(velocity[0] < 0.95 && velocity[49] > 0.03);
    for shell in (5..45).step_by(5) {
        assert!(
            (velocity[shell] - predicted[shell]).abs() < 0.02,
            "shell {shell}: {} and {}",
            velocity[shell],
            predicted[shell]
        );
    }
    let temperature = line(&result, "the temperature of the gas");
    let predicted = line(&result, "the temperature that");
    assert!(temperature[25] > temperature[0] && temperature[25] > temperature[49]);
    assert!((temperature[25] - predicted[25]).abs() < 0.01);
    let density = line(&result, "the number density of the gas");
    assert!(density[2] < 1.0 && density[47] > 1.0);
}

#[test]
fn test_9_is_run_as_it_is_asked_for() {
    let small = |seed: u64| {
        format!(
            r#"{{"test": 9, {SMALL}, "settle": 5, "time": 10, "runs": 2, "seed": {seed},
                "collision_fractions": [0.3], "short_step": 0.1, "wall_speeds": [0.5, 1.0]}}"#
        )
    };
    let first = ask(&small(40));
    assert_eq!(first, ask(&small(40)));
    assert_eq!(first.test, 9);
    assert_eq!(first.seeds, [40, 41]);
    // Every method at the step, and the run at a very short step, each at
    // the two speeds.
    assert_eq!(first.curves.len(), 5);
    assert!(first.curves.iter().all(|curve| curve.points.len() == 2));
    assert_ne!(first.curves, ask(&small(41)).curves);
    let written = serde_json::to_string(&first).unwrap();
    assert_eq!(serde_json::from_str::<TestResult>(&written).unwrap(), first);

    for (json, why) in [
        (
            r#"{"test": 9, "radii": [300, 200]}"#,
            "the outer cylinder must be outside",
        ),
        (
            r#"{"test": 9, "radii": [0, 50]}"#,
            "needs an inner cylinder",
        ),
        (
            r#"{"test": 9, "wall_speeds": []}"#,
            "needs a speed of the inner cylinder",
        ),
        (r#"{"test": 9, "wall_speeds": [0]}"#, "must be above 0"),
        (r#"{"test": 9, "wall_speeds": [1, 1]}"#, "given twice"),
        (
            r#"{"test": 9, "wall_speeds": [9]}"#,
            "a speed of the inner cylinder must be between",
        ),
        (r#"{"test": 9, "height": 0}"#, "the height must be between"),
        (r#"{"test": 11, "layers": 0}"#, "the layers must be between"),
        (r#"{"test": 11, "layers": 4}"#, "8 layers at the least"),
    ] {
        let refused = refused(json);
        assert!(refused.contains(why), "{json}: {refused}");
    }
}

#[test]
fn test_11_a_gas_too_thin_for_vortices_has_none() {
    // The small cylinders, with mirrors a gap apart: the Reynolds number
    // of the gas is a quarter of what vortices need.
    let small = |seed: u64| {
        format!(
            r#"{{"test": 11, "radii": [80, 100], "height": 20, "cells": 20, "layers": 20,
                "particles": 40000, "time": 400, "runs": 2, "seed": {seed},
                "methods": ["bird", "hdsmc-2"], "collision_fractions": [0.3], "short_step": 0,
                "wall_speeds": [1.5, 1.0]}}"#
        )
    };
    let result = ask(&small(7));
    assert_eq!(result.test, 11);
    assert!(result.cells_large_enough, "{:?}", result.notes);
    let least = result.parameters["least_strength_of_vortices"];
    assert!((least - 5.0 * 2.0 / 200.0).abs() < 1e-12);
    for method in ["bird", "hdsmc-2"] {
        // The speeds are put in order.
        let strength = curve(&result, method, "the strength of the vortices in the end");
        assert_eq!(strength.points.len(), 2);
        assert_eq!((strength.points[0].x, strength.points[1].x), (1.0, 1.5));
        for point in &strength.points {
            assert!(point.measured.mean * point.x < least, "{point:?}");
        }
        // Without vortices the torque is that of the flow without them,
        // loosely: the gap is narrow.
        for point in &curve(&result, method, "the torque").points {
            assert!((point.measured.mean - 1.0).abs() < 0.05, "{point:?}");
        }
    }
    // Nothing grows, and there is no critical speed to give.
    assert!(
        result
            .curves
            .iter()
            .all(|curve| !curve.quantity.contains("growth") && !curve.quantity.contains("critical"))
    );
    assert!(
        result
            .notes
            .iter()
            .any(|note| note.contains("the viscosity predicts no vortices"))
    );
    // The strength along the time, for each method at each speed.
    let along = result
        .lines
        .iter()
        .filter(|line| {
            line.name
                .starts_with("the strength of the vortices along the time")
        })
        .count();
    assert_eq!(along, 4);

    assert_eq!(result, ask(&small(7)));
    assert_ne!(result.curves, ask(&small(8)).curves);
    let written = serde_json::to_string(&result).unwrap();
    assert_eq!(
        serde_json::from_str::<TestResult>(&written).unwrap(),
        result
    );
}

/// Vortices need a wide gap and a long run: some ten minutes, so this is not run
/// with the other checks. `cargo test -- --ignored` runs it.
#[test]
#[ignore = "takes some ten minutes"]
fn test_11_vortices_form_above_the_critical_speed_and_not_below() {
    let result = ask(
        r#"{"test": 11, "runs": 2, "methods": ["bird"], "collision_fractions": [0.5],
            "short_step": 0, "wall_speeds": [1.2, 2.4], "time": 6000}"#,
    );
    let least = result.parameters["least_strength_of_vortices"];
    let strength = &curve(&result, "bird", "the strength of the vortices in the end").points;
    assert!(strength[0].measured.mean * 1.2 < least, "{:?}", strength[0]);
    assert!(
        strength[1].measured.mean * 2.4 > 4.0 * least,
        "{:?}",
        strength[1]
    );
    // The vortices carry angular momentum across the gap.
    let torque = &curve(&result, "bird", "the torque").points;
    assert!(
        (torque[0].measured.mean - 1.0).abs() < 0.03,
        "{:?}",
        torque[0]
    );
    assert!(torque[1].measured.mean > 1.1, "{:?}", torque[1]);
}

#[test]
fn the_cylinders_are_asked_for_as_they_are_described() {
    let described = describe();
    for test in described
        .tests
        .iter()
        .filter(|test| [9, 11].contains(&test.test))
    {
        assert!(!test.browser);
        assert_eq!(test.gas, "variable hard spheres");
        let request = &test.request;
        assert_eq!(request.gas, Some(Gas::VariableHardSpheres));
        // Kuhlthau's cylinders: a radius ratio of 0.8.
        let [inner, outer] = request.radii.unwrap();
        assert!((inner / outer - 0.8).abs() < 1e-4);
        assert!(warnings(request).is_empty());
        let written = serde_json::to_string(request).unwrap();
        assert_eq!(&serde_json::from_str::<Request>(&written).unwrap(), request);
    }
    assert_eq!(
        described
            .tests
            .iter()
            .filter(|test| [9, 11].contains(&test.test))
            .count(),
        2
    );
}

#[test]
fn the_flow_that_the_equations_give_is_that_of_the_gas_of_the_tests() {
    // The gas of Tests 9 and 11 at the fastest speed of Kuhlthau's
    // experiment: the numbers that the plan gives.
    let fluid = Fluid::of(Gas::VariableHardSpheres);
    assert!((fluid.viscosity - 1.5935).abs() < 1e-4);
    assert_eq!((fluid.slip, fluid.jump), (2.22, 4.37));
    let radii = [203.96, 254.95];
    let flow = flow_between_cylinders(fluid, radii, 1.5409, [1.0, 1.0], 200);
    let slow = 4.0 * std::f64::consts::PI * fluid.viscosity * 1.5409 * radii[0] * radii[1].powi(2)
        / (radii[1].powi(2) - radii[0].powi(2));
    assert!(
        (flow.torque / slow - 0.9695).abs() < 2e-3,
        "{}",
        flow.torque / slow
    );
    let hottest = flow.temperature.iter().fold(0.0_f64, |a, &b| a.max(b));
    assert!((hottest - 1.110).abs() < 2e-3, "{hottest}");
}
