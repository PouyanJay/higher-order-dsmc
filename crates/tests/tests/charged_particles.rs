//! The checks on Test 19, a plasma coming to rest, which step 11 of the
//! build plan adds, and on what `charged-particles.md` says of the gas of
//! the time `ε` that the schemes of plasma physics make. Each in runs of a
//! few seconds: the full runs are made ahead of time.

use hdsmc::charged::{ChargedParticles, Turn};
use hdsmc_tests::exact::HotterAlongOneAxis;
use hdsmc_tests::gas::{anisotropy, bring_to_rest_at_unit_temperature, gas_at_rest};
use hdsmc_tests::method::Scheme;
use hdsmc_tests::request::stream;
use hdsmc_tests::result::{Curve, Measured};
use hdsmc_tests::test_19::{LEFT_BY_THE_PLASMA, STRENGTH, TEMPERATURES, TURNS};
use hdsmc_tests::{Method, Request, TestResult, describe, run};

fn request(json: &str) -> Request {
    serde_json::from_str(json).expect("a request that can be read")
}

fn ask(json: &str) -> TestResult {
    run(&request(json)).expect("a test that runs")
}

fn curve<'a>(result: &'a TestResult, method: &str, look: &str, turn: Turn) -> &'a Curve {
    let method: Method = method.parse().unwrap();
    let quantity = format!("{look}, {}", turn.label());
    result
        .curves
        .iter()
        .find(|curve| curve.method == method && curve.quantity == quantity)
        .unwrap_or_else(|| panic!("no curve of {method}, {quantity}"))
}

const AT_THE_TIME: &str = "what is left of the difference of the temperatures at the time";
const ONE_STEP: &str = "what one step leaves of the difference of the temperatures";

#[test]
fn one_pairing_of_the_particles_leaves_what_the_formula_says() {
    // Every particle in one pair for the time ε, from a gas of
    // independent particles: the mean of what is left is the formula, in
    // a cell of any size, for every way of drawing the angle.
    let [along, across] = TEMPERATURES;
    let formulas = HotterAlongOneAxis::new(along, across);
    for turn in TURNS {
        for pairing in [0.2, 0.03] {
            let gas = ChargedParticles::new(1.0 / pairing, STRENGTH * pairing, turn);
            let left: Vec<f64> = (0..12)
                .map(|seed| {
                    let mut rng = stream(seed, &[19]);
                    let mut velocities = gas_at_rest(100_000, [along, across, across], &mut rng);
                    bring_to_rest_at_unit_temperature(&mut velocities);
                    let before = anisotropy(&velocities);
                    Scheme::new(Method::Nanbu, 1.0)
                        .collide(&mut velocities, pairing, &gas, &mut rng)
                        .expect("a step that is taken");
                    anisotropy(&velocities) / before
                })
                .collect();
            let measured = Measured::of(&left);
            let wanted = formulas.left_by_one_pairing(turn, STRENGTH, pairing);
            assert!(measured.error < 2e-3);
            assert!(
                (measured.mean - wanted).abs() < 4.0 * measured.error,
                "{turn:?} at {pairing}: {} ± {} is left, and the formula has {wanted}",
                measured.mean,
                measured.error
            );
        }
    }
}

#[test]
fn test_19_runs_every_method_on_the_gas_of_each_time() {
    let result = ask(r#"{"test":19,"particles":40000,"runs":48,"seed":3,
                        "collision_fractions":[0.25,0.125]}"#);
    assert_eq!(result.test, 19);
    // Four methods and four ways of drawing the angle at the time, and
    // the first step of Nanbu's scheme for each of the four ways.
    assert_eq!(result.curves.len(), 4 * 4 + 4);
    assert_eq!(result.lines.len(), 4);
    assert!(result.cells_large_enough);
    assert!(
        result.notes[3].contains("is within four of its errors"),
        "{}",
        result.notes[3]
    );

    for turn in TURNS {
        // The first step of Nanbu's scheme against its formula.
        for point in &curve(&result, "nanbu", ONE_STEP, turn).points {
            assert_eq!(point.predicted, Some(point.exact));
            assert!(point.off.mean.abs() < 4.0 * point.off.error + 1e-12);
        }
        // At the time, what is held against is the plasma.
        for method in ["nanbu", "bird", "hdsmc-2", "hdsmc-3"] {
            for point in &curve(&result, method, AT_THE_TIME, turn).points {
                assert_eq!(point.exact, LEFT_BY_THE_PLASMA);
                assert_eq!(point.predicted, None);
                let off = point.measured.mean - LEFT_BY_THE_PLASMA;
                assert!((point.off.mean - off).abs() < 1e-12);
            }
        }
        // H-DSMC of the second and third orders are on the gas of the
        // time, as Bird's scheme is: what they leave is what it leaves,
        // within the scatter.
        let bird = &curve(&result, "bird", AT_THE_TIME, turn).points;
        for method in ["hdsmc-2", "hdsmc-3"] {
            for (point, of_bird) in curve(&result, method, AT_THE_TIME, turn)
                .points
                .iter()
                .zip(bird)
            {
                let apart = point.measured.mean - of_bird.measured.mean;
                let error = point.measured.error.hypot(of_bird.measured.error);
                assert!(
                    apart.abs() < 4.0 * error + 4e-3,
                    "{method}, {turn:?}, at {}: {apart} ± {error} from Bird's scheme",
                    point.x
                );
            }
        }
    }

    // With pairs kept for a quarter of the time, Nanbu's scheme is not on
    // that gas: it leaves less than Bird's scheme does, which is nearer
    // the plasma.
    let nanbu = &curve(&result, "nanbu", AT_THE_TIME, Turn::Nanbu).points[0];
    let bird = &curve(&result, "bird", AT_THE_TIME, Turn::Nanbu).points[0];
    assert_eq!(nanbu.x, 0.25);
    assert!(bird.measured.mean - nanbu.measured.mean > 0.008);
    assert!(nanbu.measured.mean > LEFT_BY_THE_PLASMA + 0.05);

    // And the way of drawing the angle counts for more than the method.
    let left = |turn: Turn| {
        curve(&result, "nanbu", AT_THE_TIME, turn).points[0]
            .measured
            .mean
    };
    assert!(left(Turn::TakizukaAbe) > left(Turn::Nanbu) + 0.01);
    assert!(left(Turn::Nanbu) > left(Turn::OneAngle) + 0.01);
    assert!(left(Turn::OneAngle) > left(Turn::ForTheStress) + 0.01);
}

#[test]
fn test_19_is_the_same_twice_and_says_what_it_does_not_take() {
    let json = r#"{"test":19,"particles":3000,"runs":4,"collision_fractions":[0.5,0.25],
                   "methods":["nanbu","hdsmc-2"]}"#;
    assert_eq!(
        serde_json::to_string(&ask(json)).unwrap(),
        serde_json::to_string(&ask(json)).unwrap()
    );

    let refused = |json: &str| run(&request(json)).expect_err("a request that is refused");
    assert!(refused(r#"{"test":19,"time":2}"#).contains("the time of Test 19 is 1"));
    assert!(
        refused(r#"{"test":19,"methods":["trmc-2"]}"#)
            .contains("does not take the time relaxed method")
    );
    assert!(refused(r#"{"test":19,"methods":["exact-weights"]}"#).contains("and not"));
    // A time that the time of the test is not a whole number of.
    assert!(refused(r#"{"test":19,"collision_fractions":[0.3]}"#).contains("not a whole number"));
    // The second order takes steps of two thirds of the time of a pair:
    // one and a half of them is not a whole number.
    assert!(
        refused(r#"{"test":19,"collision_fractions":[1.0],"methods":["hdsmc-2"]}"#)
            .contains("not a whole number")
    );

    let described = describe();
    let test = described.tests.iter().find(|test| test.test == 19).unwrap();
    assert_eq!(test.title, "A plasma coming to rest");
}
