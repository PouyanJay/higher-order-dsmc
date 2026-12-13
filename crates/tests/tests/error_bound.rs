//! The checks on Test 18, the bound on the error of the time step that
//! step 10 of the build plan adds, and on what the proof of the bound
//! takes of the particles (`error-bound.md`). Each in runs of a few
//! seconds: the full runs are made ahead of time.

use hdsmc::gas::MaxwellMolecules;
use hdsmc_tests::exact::{Bkw, Moments, bound_of_one_step, power};
use hdsmc_tests::gas::{bkw_gas, bring_to_rest_at_unit_temperature, mean_of};
use hdsmc_tests::method::Scheme;
use hdsmc_tests::request::stream;
use hdsmc_tests::result::Line;
use hdsmc_tests::{Method, Request, TestResult, describe, run};

fn request(json: &str) -> Request {
    serde_json::from_str(json).expect("a request that can be read")
}

fn ask(json: &str) -> TestResult {
    run(&request(json)).expect("a test that runs")
}

fn line<'a>(result: &'a TestResult, method: &str, name: &str, quantity: &str) -> &'a Line {
    let method: Method = method.parse().unwrap();
    result
        .lines
        .iter()
        .find(|line| {
            line.method == Some(method)
                && line.name == name
                && line.quantity.as_deref() == Some(quantity)
        })
        .unwrap_or_else(|| panic!("no line {name} of {quantity} of {method}"))
}

const NOT_COLLIDED: &str = "the particles that have not yet collided";
const STRESS: &str = "the stress";
const ONE_STEP: &str = "the error of one step, by the probabilities of the step";
const AT_THE_TIME: &str = "the error at the time, by the probabilities of the step";

#[test]
fn test_18_the_scheme_is_under_its_bounds_and_of_its_order() {
    // The lines have no particles in them: one small run gives them all.
    let result = ask(r#"{"test": 18, "particles": 1000, "runs": 1}"#);
    assert_eq!(result.test, 18);
    let expected = [3.0, 13.0 / 3.0, 25.0 / 4.0, 541.0 / 60.0, 4683.0 / 360.0];
    for (order, constant) in (1..=5).zip(expected) {
        let method = format!("hdsmc-{order}");
        let name = format!("bound of one step, order {order}");
        assert!((result.parameters[&name] - constant).abs() < 1e-12);
        assert_eq!(bound_of_one_step(order), result.parameters[&name]);

        // The whole distribution: under the bound of one step at every
        // step, from the longest that the order takes, and the bound at
        // the time is the same with (e^T - 1) / ζ steps of it.
        let off = line(&result, &method, ONE_STEP, "the distribution");
        let bound = line(
            &result,
            &method,
            "the bound of the error of one step",
            "the distribution",
        );
        let later = line(
            &result,
            &method,
            "the bound of the error at the time",
            "the distribution",
        );
        assert_eq!(off.x[0], 2.0 / (order + 1) as f64);
        assert_eq!(off.x.len(), 5);
        for (((&zeta, off), bound), later) in off.x.iter().zip(&off.y).zip(&bound.y).zip(&later.y) {
            assert!(off < bound, "{method} at {zeta}: {off} {bound}");
            let of_the_note = constant * power(zeta, order + 1);
            assert!((bound / of_the_note - 1.0).abs() < 1e-12);
            let at_the_time = of_the_note * (2.0_f64.exp() - 1.0) / zeta;
            assert!((later / at_the_time - 1.0).abs() < 1e-12);
        }
        let slope = result.parameters[&format!("slope of one step of the scheme, order {order}")];
        assert!(
            (slope - (order + 1) as f64).abs() < 0.08,
            "{method} {slope}"
        );
        let slope = result.parameters[&format!("slope at the time of the scheme, order {order}")];
        assert!((slope - order as f64).abs() < 0.1, "{method} {slope}");

        // A quantity that relaxes at one rate: (λζ)^(m+1) / (m+1)! in
        // one step and λT (λζ)^m / (m+1)! at the time 2, at the most.
        let factorial: f64 = (1..=order + 1).map(|k| k as f64).product();
        for (quantity, rate) in [
            (NOT_COLLIDED, 1.0),
            (STRESS, 0.5),
            ("the heat flux", 1.0 / 3.0),
        ] {
            let one_step = line(&result, &method, ONE_STEP, quantity);
            let at_the_time = line(&result, &method, AT_THE_TIME, quantity);
            for (&zeta, &off) in one_step.x.iter().zip(&one_step.y) {
                let bound = power(rate * zeta, order + 1) / factorial;
                assert!(off <= bound * (1.0 + 1e-9), "{method} {quantity} {zeta}");
                // And not far under it: the bound is the first term
                // that the step leaves out.
                assert!(
                    off > 0.6 * bound || off < 1e-11,
                    "{method} {quantity} {zeta}"
                );
            }
            for (&zeta, &off) in at_the_time.x.iter().zip(&at_the_time.y) {
                let bound = rate * 2.0 * power(rate * zeta, order) / factorial;
                assert!(off <= bound * (1.0 + 1e-9), "{method} {quantity} {zeta}");
            }
        }

        // The eighth moment, which is not linear: of the order all the
        // same, at the two shortest steps that are kept.
        let eighth = line(&result, &method, ONE_STEP, "the eighth moment of the speed");
        if order <= 3 {
            let n = eighth.x.len();
            let slope = (eighth.y[n - 2] / eighth.y[n - 1]).ln() / 2.0_f64.ln();
            assert!(
                (slope - (order + 1) as f64).abs() < 0.15,
                "{method} {slope}"
            );
        }
    }
    assert!(result.notes[1].contains("Every one of them is under its bound."));
}

#[test]
fn test_18_the_particles_follow_the_scheme() {
    let result = ask(r#"{"test": 18, "particles": 20000, "runs": 120, "seed": 4,
            "methods": ["hdsmc-1", "hdsmc-2", "hdsmc-3"]}"#);
    assert_eq!(result.curves.len(), 2 * 2 * 3);
    assert!(result.cells_large_enough);
    for curve in &result.curves {
        let order = curve.method.order().unwrap();
        let after_one_step = curve.quantity.starts_with("what one step leaves of");
        let rate = if curve.quantity.ends_with(STRESS) {
            0.5
        } else {
            1.0
        };
        assert!(curve.points.len() >= 9);
        for point in &curve.points {
            assert!(point.x <= 2.0 / (order + 1) as f64 + 1e-12);
            assert_eq!(point.off.runs, 120);
            // What is left is what the scheme leaves: the series of the
            // step, to the power of the number of steps.
            let predicted = point.predicted.unwrap();
            let steps = (2.0 / point.x).round() as usize;
            let series = hdsmc_tests::exact::series_of_the_exponential(-rate * point.x, order);
            let of_the_scheme = if after_one_step {
                series
            } else {
                power(series, steps)
            };
            assert!((predicted - of_the_scheme).abs() < 1e-14);
            let exact = if after_one_step {
                (-rate * point.x).exp()
            } else {
                (-rate * 2.0).exp()
            };
            assert!((point.exact - exact).abs() < 1e-15);
            // A whole number of particles is left in the first group:
            // half a particle of 20 000 is the least that it can be off.
            let off = point.measured.mean - predicted;
            assert!(
                off.abs() < 5.0 * point.measured.error + 0.5 / 20000.0,
                "{} {} at {}: {off} ± {}",
                curve.label,
                curve.quantity,
                point.x,
                point.measured.error
            );
        }
    }

    // The first order is off by far more than the particles scatter, at
    // every step, and with the slope of the scheme: near 2 in one step
    // and near 1 at the time.
    for (look, slope_of_the_order) in [
        ("what one step leaves of", 2.0),
        ("what is left at the time of", 1.0),
    ] {
        for quantity in [NOT_COLLIDED, STRESS] {
            let of = format!("H-DSMC of the first order, {look} {quantity}");
            let measured = result.parameters[&format!("slope measured, {of}")];
            let error = result.parameters[&format!("slope measured, {of}, its error")];
            let scheme = result.parameters[&format!("slope of the scheme there, {of}")];
            assert!(
                (measured - scheme).abs() < 5.0 * error + 0.02,
                "{of}: {measured} {scheme}"
            );
            assert!((scheme - slope_of_the_order).abs() < 0.2, "{of}: {scheme}");
        }
    }
    // And the second order with a slope one higher, where the particles
    // that have not collided show it.
    let of = format!("H-DSMC of the second order, what one step leaves of {NOT_COLLIDED}");
    let measured = result.parameters[&format!("slope measured, {of}")];
    assert!((measured - 2.9).abs() < 0.1, "{measured}");
    assert!(result.notes[3].contains("stands clear of their scatter"));
}

#[test]
fn test_18_is_the_same_twice_and_refuses_a_step_that_does_not_divide_the_time() {
    let small = r#"{"test": 18, "particles": 3000, "runs": 3, "seed": 21}"#;
    let first = ask(small);
    assert_eq!(first, ask(small));
    assert_eq!(first.seeds, [21, 22, 23]);
    assert_ne!(first.curves, ask(&small.replace("21", "22")).curves);

    // A method is not changed by what is run beside it.
    let alone = ask(r#"{"test": 18, "particles": 3000, "runs": 3, "seed": 21,
            "methods": ["hdsmc-2"], "collision_fractions": [0.5]}"#);
    assert_eq!(alone.curves.len(), 4);
    for curve in &alone.curves {
        let beside = first
            .curves
            .iter()
            .find(|other| other.method == curve.method && other.quantity == curve.quantity)
            .unwrap();
        let point = beside.points.iter().find(|point| point.x == 0.5).unwrap();
        assert_eq!(&curve.points[0], point);
    }

    // Too few runs to know their scatter: no slope is fitted.
    assert!(
        first
            .parameters
            .keys()
            .all(|name| !name.starts_with("slope measured"))
    );
    assert!(first.notes[3].contains("of no method stands clear"));

    let refused = run(&request(r#"{"test": 18, "collision_fractions": [0.3]}"#))
        .expect_err("a request that is refused");
    assert_eq!(
        refused,
        "the time, 2, is not a whole number of steps of 0.3"
    );
    // Another time, with steps that divide it.
    let other = ask(r#"{"test": 18, "particles": 2000, "runs": 2, "time": 1.2,
            "methods": ["hdsmc-2"], "collision_fractions": [0.6, 0.3]}"#);
    assert_eq!(other.parameters["time"], 1.2);
    assert!((other.curves[2].points[0].exact - (-1.2_f64).exp()).abs() < 1e-15);

    let described = describe();
    let test = described.tests.iter().find(|test| test.test == 18).unwrap();
    assert_eq!(test.title, "A bound on the error of the time step");
    assert_eq!(test.gas, "Maxwell molecules");
    assert!(!test.browser);
}

#[test]
fn one_collision_of_every_particle_gives_the_moments_of_krook_and_wu() {
    // The first order at the step 1 leaves no particle as it was and
    // collides every one once, with a partner drawn from the gas. So the
    // moments of the speed after it are those of one collision, which
    // the proof of the bound takes from Krook and Wu:
    // z_n' = Σ_k z_k z_{n-k} / (n + 1).
    let bkw = Bkw::from_the_farthest();
    let before = Moments::of_bkw(bkw.k_at_the_start, 4);
    let expected = Moments::of_a_collision(&before, &before);
    assert!((expected[2] - 2.68 / 3.0).abs() < 1e-15);

    let gas = MaxwellMolecules::new(1.0);
    let in_equilibrium = [1.0, 3.0, 15.0, 105.0, 945.0];
    let runs = 8;
    let mut measured = [0.0; 5];
    for seed in 0..runs {
        let mut velocities = bkw_gas(200_000, bkw.k_at_the_start, &mut stream(seed, &[1]));
        bring_to_rest_at_unit_temperature(&mut velocities);
        let mut scheme = Scheme::new(Method::HDsmc(1), 1.0);
        scheme
            .collide(&mut velocities, 1.0, &gas, &mut stream(seed, &[2]))
            .expect("a step that is taken");
        for (n, sum) in measured.iter_mut().enumerate() {
            let moment = mean_of(&velocities, |v| {
                power(v[0] * v[0] + v[1] * v[1] + v[2] * v[2], n)
            });
            *sum += moment / in_equilibrium[n] / runs as f64;
        }
    }
    // The fourth, the sixth and the eighth moment, each well away from
    // what it was before the step and from equilibrium.
    for (n, tolerance) in [(2, 0.002), (3, 0.006), (4, 0.02)] {
        assert!(
            (measured[n] - expected[n]).abs() < tolerance,
            "z_{n}: {} against {}",
            measured[n],
            expected[n]
        );
        assert!((expected[n] - before[n]).abs() > 5.0 * tolerance);
    }
    assert!((measured[1] - 1.0).abs() < 1e-12);
}
