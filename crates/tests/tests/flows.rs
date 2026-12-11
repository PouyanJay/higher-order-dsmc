//! The tests of a gas between two planes, each held to what is known of
//! it, in runs of a few seconds: the full runs are made ahead of time.

use std::process::Command;

use hdsmc_tests::result::{Curve, Point};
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

fn errors_from(point: &Point, answer: f64) -> f64 {
    (point.measured.mean - answer) / point.measured.error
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

#[test]
fn test_8_the_beam_is_attenuated_as_the_step_of_each_method_says() {
    let result = ask(r#"{"test": 8, "runs": 48}"#);
    assert!(result.cells_large_enough, "{:?}", result.notes);
    assert_eq!(result.curves.len(), 7);
    let mut held = 0;
    for curve in &result.curves {
        for point in &curve.points {
            let errors = errors_from(point, point.predicted.unwrap());
            assert!(
                errors.abs() < 4.5,
                "{} at {:?}, depth {}: {} ± {} measured, {:?} predicted",
                curve.method,
                curve.collision_fraction,
                point.x,
                point.measured.mean,
                point.measured.error,
                point.predicted
            );
            held += 1;
        }
    }
    assert_eq!(held, 56);

    let at_half_a_step = |method: &str| {
        let method: Method = method.parse().unwrap();
        let curve = result
            .curves
            .iter()
            .find(|curve| curve.method == method && curve.collision_fraction == Some(0.5))
            .unwrap();
        // The cell two mean free paths of the beam into the gas.
        &curve.points[4]
    };
    // Bird's scheme keeps the law. Nanbu's has lost more than half of the
    // beam that should arrive, and the second order lets a tenth too much
    // through: its share of a step is above e^{-ζ}.
    let bird = at_half_a_step("bird");
    assert!(errors_from(bird, bird.exact).abs() < 4.0);
    let nanbu = at_half_a_step("nanbu");
    assert!(nanbu.measured.mean < 0.55 * nanbu.exact);
    assert!(errors_from(nanbu, nanbu.exact) < -10.0);
    let second = at_half_a_step("hdsmc-2");
    assert!(errors_from(second, second.exact) > 4.0);
    assert!((second.measured.mean / second.exact - 1.13).abs() < 0.06);

    // The third order has no room at 0.5 in a flow, and the result says so.
    assert!(
        result
            .notes
            .iter()
            .any(|note| note.contains("third order is left out at a step of 0.5"))
    );
    // The law in a gas of even density is e^{-x/λ} over each cell.
    let law = &result.lines[0];
    assert!((law.y[0] - (1.0 - (-0.5_f64).exp()) / 0.5).abs() < 1e-12);
}

#[test]
fn test_5_the_viscosity_of_a_sheared_gas_is_that_of_the_step() {
    // Nanbu's scheme at ζ = 0.5 relaxes the stress of Maxwell molecules by
    // 1 - ζ/2 a step, and its gas is an eighth less viscous than it should
    // be. The gap is narrow and its cells wide, to be quick, so the two
    // are held to their ratio, and Bird's scheme to the theory loosely.
    let result = ask(
        r#"{"test": 5, "length": 20, "cells": 40, "particles": 20000, "wall_speed": 1.0,
            "settle": 150, "time": 600, "runs": 8, "methods": ["bird", "nanbu"],
            "collision_fractions": [0.5], "short_step": 0, "wave_runs": 0}"#,
    );
    assert!(result.cells_large_enough);
    let bird = &curve(&result, "bird", "the viscosity, over").points[0];
    let nanbu = &curve(&result, "nanbu", "the viscosity, over").points[0];
    assert!((bird.measured.mean - 1.0).abs() < 0.03, "{bird:?}");
    assert!(bird.measured.error < 0.006);
    let (measured, error) = ratio(nanbu, bird);
    let predicted = nanbu.predicted.unwrap() / bird.predicted.unwrap();
    assert!((predicted - 0.875 / 1.0052).abs() < 1e-4);
    assert!(
        (measured - predicted).abs() < 4.0 * error && error < 0.006,
        "{measured} ± {error}, {predicted} predicted"
    );
    // The gas slips at the walls by some 1.4 mean free paths, and is
    // warmest in the middle.
    let slip = result.parameters["slip"];
    assert!((2.3..3.4).contains(&slip), "{slip}");
    let temperature = result
        .lines
        .iter()
        .find(|line| line.name == "the temperature of the gas")
        .unwrap();
    assert!(temperature.y[20] > temperature.y[1] && temperature.y[20] > 1.0);
    // The lines of what each method is to give go as far as its step.
    assert_eq!(result.lines.len(), 4);
    assert_eq!(result.lines[1].method, Some(Method::Nanbu));
}

#[test]
fn test_5_a_shear_wave_dies_at_the_rate_of_the_viscosity_of_the_step() {
    let result = ask(
        r#"{"test": 5, "length": 20, "cells": 40, "particles": 20000, "wall_speed": 1.0,
            "settle": 1, "time": 2, "runs": 2, "methods": ["bird", "nanbu"],
            "collision_fractions": [0.5], "short_step": 0, "wave_runs": 12,
            "wave_length": 60}"#,
    );
    let of_the_wave = "the viscosity by the rate at which a shear wave dies";
    let bird = &curve(&result, "bird", of_the_wave).points[0];
    let nanbu = &curve(&result, "nanbu", of_the_wave).points[0];
    // A wave 60 long dies 2.9% slower than a long one, which is taken
    // out, and Nanbu's less viscous gas by a little less.
    assert!((bird.measured.mean - 1.0).abs() < 0.025, "{bird:?}");
    let (measured, error) = ratio(nanbu, bird);
    let predicted = nanbu.predicted.unwrap() / bird.predicted.unwrap();
    assert!(predicted > 0.875 / 1.0052 && predicted < 0.885 / 1.0052);
    assert!(
        (measured - predicted).abs() < 4.0 * error && error < 0.012,
        "{measured} ± {error}, {predicted} predicted"
    );
    assert_eq!(bird.measured.runs, 12);
    assert!(
        result
            .notes
            .iter()
            .any(|note| note.contains("The shear wave is 60 long"))
    );
}

#[test]
fn test_6_the_heat_conduction_is_that_of_the_step() {
    // The heat flux of Maxwell molecules relaxes at a third of the
    // collision rate: Nanbu's scheme at ζ = 0.5 conducts a twelfth less.
    let result = ask(
        r#"{"test": 6, "length": 20, "cells": 40, "particles": 40000,
            "wall_temperatures": [1.2, 0.8], "wall_speed": 0,
            "settle": 150, "time": 600, "runs": 8, "methods": ["bird", "nanbu"],
            "collision_fractions": [0.5], "short_step": 0}"#,
    );
    assert!(result.cells_large_enough);
    let bird = &curve(&result, "bird", "the heat conduction").points[0];
    let nanbu = &curve(&result, "nanbu", "the heat conduction").points[0];
    // A gap of 12 mean free paths is narrow for this: the layers at the
    // walls reach into its middle half, and take a twentieth off the heat
    // conduction (0.994 ± 0.005 in a gap twice as wide, and 1.004 ± 0.003
    // in one four times as wide). The two schemes are held to their ratio.
    assert!((bird.measured.mean - 0.95).abs() < 0.04, "{bird:?}");
    let (measured, error) = ratio(nanbu, bird);
    let predicted = (1.0 - 0.5 / 6.0) / bird.predicted.unwrap();
    assert!((nanbu.predicted.unwrap() - (1.0 - 0.5 / 6.0)).abs() < 1e-12);
    assert!(
        (measured - predicted).abs() < 4.0 * error && error < 0.01,
        "{measured} ± {error}, {predicted} predicted"
    );
    // Heat goes from the hot wall at x = 0 to the cold one, and the gas is
    // densest where it is coldest.
    assert!(result.parameters["heat_flux"] > 0.05);
    let density = result
        .lines
        .iter()
        .find(|line| line.name == "the number density of the gas")
        .unwrap();
    assert!(density.y[38] > 1.1 && density.y[1] < 0.9);
    // No sheared gas was asked for, so there is no Prandtl number.
    assert!(
        result
            .curves
            .iter()
            .all(|curve| curve.quantity != "the Prandtl number")
    );
}

#[test]
fn test_6_gives_the_prandtl_number_with_the_viscosity_of_the_same_step() {
    let result = ask(
        r#"{"test": 6, "length": 20, "cells": 40, "particles": 40000,
            "wall_temperatures": [1.1, 0.9], "wall_speed": 1.0,
            "settle": 150, "time": 300, "runs": 6, "methods": ["nanbu"],
            "collision_fractions": [0.6], "short_step": 0}"#,
    );
    let prandtl = &curve(&result, "nanbu", "the Prandtl number").points[0];
    // 2/3 for Maxwell molecules, and for Nanbu's scheme at this step
    // (1 - 0.15) / (1 - 0.1) of that: the viscosity falls faster with
    // the step than the heat conduction does.
    assert_eq!(prandtl.exact, 2.0 / 3.0);
    let predicted = 2.0 / 3.0 * 0.85 / 0.9;
    assert!((prandtl.predicted.unwrap() - predicted).abs() < 1e-12);
    assert!(
        errors_from(prandtl, predicted).abs() < 4.5 && prandtl.measured.error < 0.03,
        "{prandtl:?}"
    );
    assert_eq!(prandtl.measured.runs, 6);
    // The three quantities each have their curve and their line.
    for quantity in [
        "the heat conduction",
        "the viscosity, over",
        "the Prandtl number",
    ] {
        curve(&result, "nanbu", quantity);
        assert!(result.lines.iter().any(|line| {
            line.quantity
                .as_deref()
                .is_some_and(|of| of.starts_with(quantity))
        }));
    }
}

#[test]
fn test_10_the_motion_of_a_wall_spreads_into_the_gas_as_the_closed_form_says() {
    let result = ask(
        r#"{"test": 10, "length": 40, "cells": 80, "particles": 40000, "time": 40,
            "runs": 16, "methods": ["bird"], "collision_fractions": [0.25],
            "short_step": 0}"#,
    );
    assert!(result.cells_large_enough);
    // Both splittings, each with the momentum and three profiles.
    assert_eq!(result.curves.len(), 8);
    for how in ["flight and collisions in turn", "Strang's splitting"] {
        let momentum = result
            .curves
            .iter()
            .find(|curve| {
                curve.quantity.starts_with("the momentum") && curve.quantity.ends_with(how)
            })
            .unwrap();
        assert_eq!(
            momentum
                .points
                .iter()
                .map(|point| point.x)
                .collect::<Vec<_>>(),
            [10.0, 20.0, 40.0]
        );
        // By the end the layer is some 5 mean free paths thick, and the
        // wall has given the gas what the closed form says, to 2% and
        // the scatter.
        let end = &momentum.points[2];
        assert!(
            (end.measured.mean - 1.0).abs() < 0.02 + 4.0 * end.measured.error
                && end.measured.error < 0.02,
            "{how}: {end:?}"
        );
        let profile = result
            .curves
            .iter()
            .find(|curve| {
                curve.quantity.contains("at the end of the run") && curve.quantity.ends_with(how)
            })
            .unwrap();
        assert_eq!(profile.points.len(), 20);
        // At the wall the gas has more than half the speed of the wall and
        // less than all of it: it slips. Far above, it is at rest.
        let at_the_wall = &profile.points[0];
        assert!(
            (0.5..0.9).contains(&at_the_wall.measured.mean),
            "{at_the_wall:?}"
        );
        assert!((at_the_wall.measured.mean - at_the_wall.exact).abs() < 0.05);
        let far = profile.points.last().unwrap();
        assert!(far.measured.mean.abs() < 5.0 * far.measured.error + 0.01);
        assert!(far.exact < 0.01);
    }
}

#[test]
fn test_10_a_method_is_held_to_the_run_at_a_very_short_step() {
    // A gas of molecules is given a little less by the wall than the
    // closed form says, whatever the method, so a method is set against
    // the run at a very short step, moved by what its viscosity changes.
    // Nanbu's scheme at a step of a half has a gas an eighth less viscous,
    // which takes some 5% less from the wall.
    let result = ask(
        r#"{"test": 10, "length": 40, "cells": 80, "particles": 40000, "time": 40,
            "runs": 24, "methods": ["nanbu"], "collision_fractions": [0.5],
            "turns": ["strang"], "short_step": 0.1}"#,
    );
    let momentum = |how: &str| {
        let curve = result
            .curves
            .iter()
            .find(|curve| {
                curve.quantity.starts_with("the momentum") && curve.quantity.ends_with(how)
            })
            .unwrap();
        curve.points.last().unwrap().clone()
    };
    let short = momentum("at a very short step");
    let nanbu = momentum("Strang's splitting");
    // The run at a very short step is set against the closed form itself,
    // and is below it.
    assert!((short.predicted.unwrap() - short.exact).abs() < 2e-4);
    assert!((0.95..1.0).contains(&short.measured.mean), "{short:?}");
    // Nanbu's scheme is set against that run, less what its step costs.
    let predicted = nanbu.predicted.unwrap();
    let less = short.measured.mean - predicted;
    assert!((0.04..0.065).contains(&less), "{less}");
    let scatter = (nanbu.measured.error.powi(2) + short.measured.error.powi(2)).sqrt();
    assert!(
        (nanbu.measured.mean - predicted).abs() < 4.0 * scatter && scatter < 0.012,
        "{nanbu:?}"
    );
    assert!(
        result
            .notes
            .iter()
            .any(|note| note.contains("set from the run at a very short step"))
    );
}

#[test]
fn the_same_request_gives_the_same_flow_and_another_seed_another() {
    let small = |test: u32, seed: u64| {
        format!(
            r#"{{"test": {test}, "length": 10, "cells": 10, "particles": 4000, "settle": 5,
                "time": 10, "runs": 2, "seed": {seed}, "collision_fractions": [0.3],
                "wave_runs": 2, "wave_length": 10, "short_step": 0.1}}"#
        )
    };
    for test in [5, 6, 8, 10] {
        let first = ask(&small(test, 40));
        assert_eq!(first, ask(&small(test, 40)), "test {test}");
        assert_eq!(first.test, test);
        assert_eq!(first.seeds, [40, 41]);
        assert_eq!(first.particles, 4000);
        assert!(!first.curves.is_empty() && !first.lines.is_empty());
        assert_ne!(first.curves, ask(&small(test, 41)).curves, "test {test}");
        // It is written and read back as it was.
        let written = serde_json::to_string(&first).unwrap();
        assert_eq!(serde_json::from_str::<TestResult>(&written).unwrap(), first);
    }
}

#[test]
fn the_result_does_not_depend_on_how_many_runs_are_made_at_once() {
    let runner = env!("CARGO_BIN_EXE_hdsmc-tests");
    let with = |threads: &str, asked: &[&str]| {
        let output = Command::new(runner)
            .args(asked)
            .env("HDSMC_THREADS", threads)
            .output()
            .expect("the runner runs");
        assert!(output.status.success());
        String::from_utf8(output.stdout).unwrap()
    };
    // The runs of a flow, and the runs of the test of one cell that is run
    // by the tens of thousands for its tail.
    let a_flow = [
        "8",
        "--runs",
        "6",
        "--particles",
        "3000",
        "--time",
        "10",
        "--settle",
        "5",
    ];
    let one = with("1", &a_flow);
    assert!(one.starts_with(r#"{"ok":{"test":8"#));
    assert_eq!(one, with("5", &a_flow));
    let one_cell = ["4", "--runs", "12", "--particles", "2000"];
    let one = with("1", &one_cell);
    assert!(one.starts_with(r#"{"ok":{"test":4"#));
    assert_eq!(one, with("5", &one_cell));
}

#[test]
fn the_runner_takes_a_request_by_its_parts_and_writes_the_result_to_a_file() {
    let runner = env!("CARGO_BIN_EXE_hdsmc-tests");
    let file = std::env::temp_dir().join(format!("hdsmc-test-{}.json", std::process::id()));
    let output = Command::new(runner)
        .args([
            "8",
            "--methods",
            "bird,hdsmc-6",
            "--steps",
            "0.2",
            "--runs",
            "2",
        ])
        .args([
            "--particles",
            "800",
            "--seed",
            "9",
            "--time",
            "5",
            "--settle",
            "2",
            "--out",
        ])
        .arg(&file)
        .output()
        .expect("the runner runs");
    assert!(output.status.success());
    // The result is in the file and not written out, and the cells of 100
    // particles are warned of for the sixth order.
    assert!(output.stdout.is_empty());
    let said = String::from_utf8(output.stderr).unwrap();
    assert!(
        said.contains("warning: cells of 100 particles are few for order 6"),
        "{said}"
    );
    let written = std::fs::read_to_string(&file).unwrap();
    std::fs::remove_file(&file).unwrap();
    let same = ask(
        r#"{"test": 8, "methods": ["bird", "hdsmc-6"], "collision_fractions": [0.2],
            "runs": 2, "particles": 800, "seed": 9, "time": 5, "settle": 2}"#,
    );
    assert_eq!(
        written.trim_end(),
        format!(r#"{{"ok":{}}}"#, serde_json::to_string(&same).unwrap())
    );

    // What cannot be read as a request is not run.
    for arguments in [
        &["8", "--steps"][..],
        &["8", "steps", "0.1"],
        &["flow"],
        &[],
    ] {
        let output = Command::new(runner).args(arguments).output().unwrap();
        assert!(!output.status.success(), "{arguments:?}");
        assert!(output.stdout.is_empty());
    }
    let refused = Command::new(runner)
        .args(["8", "--runs", "1"])
        .output()
        .unwrap();
    assert!(!refused.status.success());
    assert!(
        String::from_utf8(refused.stdout)
            .unwrap()
            .starts_with(r#"{"error":"the runs"#)
    );
}

#[test]
fn a_flow_is_asked_for_as_it_is_described() {
    let described = describe();
    let flows: Vec<_> = described
        .tests
        .iter()
        .filter(|test| [5, 6, 8, 10].contains(&test.test))
        .collect();
    assert_eq!(flows.len(), 4);
    for test in &flows {
        // Only the beam through a slab is sized for a browser.
        assert_eq!(test.browser, test.test == 8);
        let request = &test.request;
        assert!(request.cells.is_some() && request.length.is_some() && request.gas.is_some());
        // Cells of hundreds of particles: the collision fraction of a cell
        // scatters with its particles, and a method near its longest step
        // must have room.
        let in_a_cell = request.particles.unwrap() as f64 / request.cells.unwrap() as f64;
        assert!(in_a_cell >= 400.0, "test {}: {in_a_cell}", test.test);
        assert!(warnings(request).is_empty());
        // The request with nothing left out is read back as it is written.
        let written = serde_json::to_string(request).unwrap();
        assert_eq!(&serde_json::from_str::<Request>(&written).unwrap(), request);
    }
    // The whole request of the test of the browser gives what the bare one
    // gives.
    let whole = flows
        .iter()
        .find(|test| test.test == 8)
        .unwrap()
        .request
        .clone();
    assert_eq!(run(&whole).unwrap(), ask(r#"{"test": 8}"#));
    // Cells too small for an order are warned of, and not refused.
    let warned = warnings(&request(
        r#"{"test": 5, "methods": ["hdsmc-4"], "particles": 4000}"#,
    ));
    assert_eq!(warned.len(), 1);
    assert!(warned[0].contains("order 4"), "{warned:?}");
    assert!(warnings(&request(r#"{"test": 1, "methods": ["hdsmc-6"]}"#)).is_empty());
}

#[test]
fn a_flow_that_cannot_be_run_is_refused_with_the_reason() {
    for (json, why) in [
        (r#"{"test": 8, "runs": 1}"#, "the runs must be between 2"),
        (r#"{"test": 8, "cells": 1}"#, "the cells must be between 2"),
        (
            r#"{"test": 8, "cells": 9000}"#,
            "no more than the particles",
        ),
        (r#"{"test": 8, "length": 0}"#, "the length must be between"),
        (r#"{"test": 8, "time": 0}"#, "the time must be between"),
        (
            r#"{"test": 8, "settle": -1}"#,
            "the time to settle must be between",
        ),
        (
            r#"{"test": 8, "beam_share": 0}"#,
            "the share of the beam must be between",
        ),
        (
            r#"{"test": 8, "beam_speed": 50}"#,
            "the speed of the beam must be between",
        ),
        (
            r#"{"test": 8, "turns": []}"#,
            "a turn of flight and collisions",
        ),
        (
            r#"{"test": 8, "turns": ["strang", "strang"]}"#,
            "given twice",
        ),
        (r#"{"test": 8, "turns": ["leapfrog"]}"#, "unknown variant"),
        (r#"{"test": 8, "gas": "argon"}"#, "unknown variant"),
        (
            r#"{"test": 5, "wall_speed": 9}"#,
            "the speed of the wall must be between",
        ),
        (
            r#"{"test": 5, "wave_runs": 1}"#,
            "the runs of the wave must be none",
        ),
        (
            r#"{"test": 5, "short_step": 2}"#,
            "the short step must be between",
        ),
        (
            r#"{"test": 6, "wall_temperatures": [1, 0]}"#,
            "the temperature of a wall must be between",
        ),
        (
            r#"{"test": 8, "collision_fractions": [0.7], "methods": ["hdsmc-2"]}"#,
            "no method takes a step",
        ),
    ] {
        let refused = refused(json);
        assert!(refused.contains(why), "{json}: {refused}");
    }
    // A step that a method takes in one cell and has no room for in a flow
    // is left out with a note, and a cell that a run refuses names itself.
    let left_out = ask(
        r#"{"test": 8, "runs": 2, "time": 5, "settle": 2, "methods": ["bird", "hdsmc-2"],
            "collision_fractions": [0.6]}"#,
    );
    assert_eq!(left_out.curves.len(), 1);
    assert!(
        left_out
            .notes
            .iter()
            .any(|note| note.contains("second order is left out at a step of 0.6"))
    );
    // 40 particles in a cell: the collision fraction of a cell scatters by
    // a sixth, and the second order at 0.55 is refused in one of them.
    let refused_in_a_run = ask(
        r#"{"test": 8, "runs": 2, "time": 20, "settle": 5, "particles": 320,
            "methods": ["bird", "hdsmc-2"], "collision_fractions": [0.55]}"#,
    );
    assert_eq!(refused_in_a_run.curves.len(), 1);
    assert!(
        refused_in_a_run
            .notes
            .iter()
            .any(|note| note.contains("a run was refused")
                && note.contains("the time step is too long")),
        "{:?}",
        refused_in_a_run.notes
    );
}
