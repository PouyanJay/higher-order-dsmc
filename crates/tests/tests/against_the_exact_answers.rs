//! Each test, run with more runs than a page has time for, against its
//! exact answer and against what each method is to give by its order.
//!
//! The seeds are fixed, so these checks give the same numbers every time.
//! A measurement is held to its answer within five of its own errors, and
//! told from a wrong answer by more than that.

use hdsmc_tests::result::{Curve, Point};
use hdsmc_tests::{Method, Request, TestResult, run};

/// How many of its own errors a measurement may be off.
const WITHIN: f64 = 5.0;

fn ask(request: &str) -> TestResult {
    let request: Request = serde_json::from_str(request).expect("a request that can be read");
    run(&request).expect("a test that runs")
}

fn curve<'a>(result: &'a TestResult, method: &str, zeta: Option<f64>, quantity: &str) -> &'a Curve {
    let method: Method = method.parse().unwrap();
    result
        .curves
        .iter()
        .find(|curve| {
            curve.method == method
                && curve.collision_fraction == zeta
                && curve.quantity.contains(quantity)
        })
        .unwrap_or_else(|| panic!("no curve of {method} at {zeta:?} of {quantity}"))
}

/// How far the measurement is from `answer`, in its own errors.
fn errors_from(point: &Point, answer: f64) -> f64 {
    let off = point.measured.mean - answer;
    if point.measured.error > 0.0 {
        off / point.measured.error
    } else if off == 0.0 {
        0.0
    } else {
        f64::INFINITY
    }
}

/// Holds every point of every curve to what its method is to give.
fn assert_as_predicted(result: &TestResult) {
    let mut held = 0;
    for curve in &result.curves {
        for point in &curve.points {
            let Some(predicted) = point.predicted else {
                continue;
            };
            let errors = errors_from(point, predicted);
            assert!(
                errors.abs() <= WITHIN,
                "test {}, {} at {:?}, {} at x = {}: {} ± {} measured and {predicted} predicted",
                result.test,
                curve.method,
                curve.collision_fraction,
                point.quantity.as_deref().unwrap_or(&curve.quantity),
                point.x,
                point.measured.mean,
                point.measured.error,
            );
            held += 1;
        }
    }
    assert!(held > 0);
    assert!(result.cells_large_enough, "{:?}", result.notes);
}

/// The point of a curve nearest to `x`.
fn at(curve: &Curve, x: f64) -> &Point {
    curve
        .points
        .iter()
        .min_by(|a, b| (a.x - x).abs().total_cmp(&(b.x - x).abs()))
        .unwrap()
}

#[test]
fn test_1_the_beam_dies_out_as_the_order_of_each_method_says() {
    let result = ask(r#"{"test": 1, "particles": 20000, "runs": 48, "seed": 100}"#);
    assert_as_predicted(&result);
    assert_eq!(result.curves.len(), 12);

    for zeta in [0.1, 0.3, 0.5] {
        // Bird's scheme has no error of the time step here: its
        // prediction is the exact answer.
        let bird = curve(&result, "bird", Some(zeta), "beam");
        for point in &bird.points {
            assert!((point.predicted.unwrap() - point.exact).abs() < 1e-14);
        }
        // The first point is the start, where the whole beam is left.
        assert_eq!(bird.points[0].x, 0.0);
        assert_eq!(bird.points[0].measured.mean, 1.0);
        assert_eq!(bird.points.len(), (3.0 / zeta).round() as usize + 1);
    }

    // After one step of a half, Nanbu's scheme has left a half of the
    // beam, the second order 5/8 and the third 29/48, where the collision
    // equation leaves e^{-1/2}.
    for (method, left) in [("nanbu", 0.5), ("hdsmc-2", 0.625), ("hdsmc-3", 29.0 / 48.0)] {
        let point = &curve(&result, method, Some(0.5), "beam").points[1];
        assert_eq!(point.x, 0.5);
        assert!((point.predicted.unwrap() - left).abs() < 1e-15);
        assert!((point.exact - (-0.5_f64).exp()).abs() < 1e-15);
    }

    // The first and the second order are told from the exact answer, and
    // from each other.
    let nanbu = at(curve(&result, "nanbu", Some(0.5), "beam"), 1.0);
    let second = at(curve(&result, "hdsmc-2", Some(0.5), "beam"), 1.0);
    let third = at(curve(&result, "hdsmc-3", Some(0.5), "beam"), 1.0);
    assert!(errors_from(nanbu, nanbu.exact) < -30.0);
    assert!(errors_from(second, second.exact) > 8.0);
    assert!(nanbu.off.mean.abs() > 4.0 * second.off.mean.abs());
    assert!(second.off.mean.abs() > 4.0 * third.off.mean.abs());
}

#[test]
fn test_2_the_beam_among_hard_spheres_dies_out_at_the_rate_of_kinetic_theory() {
    let result = ask(r#"{"test": 2, "particles": 20000, "runs": 48, "seed": 200}"#);
    assert_as_predicted(&result);

    // The rate of a beam of four thermal speeds in the rest of the cell:
    // 0.98 (σ_T/β) [e^{-8}/√π + (x + 1/2x) erf(x)] with x = 4β.
    let time = result.parameters["time_between_collisions_of_the_beam"];
    assert!((1.0 / time - 4.164_998_486).abs() < 1e-8, "{}", 1.0 / time);

    for curve in &result.curves {
        let zeta = curve.collision_fraction.unwrap();
        let counted = &curve.counted;
        // Most pairs are turned down, none is above the bound, and the
        // pairs selected are N ζ / 2 a step.
        let turned_down = counted.dummy_collisions as f64 / counted.collisions as f64;
        assert!((0.7..0.95).contains(&turned_down), "{turned_down}");
        assert_eq!(counted.above_the_bound, 0);
        let asked = counted.steps as f64 * 0.5 * 20_000.0 * zeta;
        assert!(
            (counted.collisions as f64 - asked).abs() <= 48.0 * 4.0,
            "{} pairs and {asked} asked for",
            counted.collisions
        );
        // The curve ends near the time asked for, in times of the beam:
        // the first run reaches it, and the steps of the others are a
        // little longer or shorter with their own bounds.
        let end = curve.points.last().unwrap().x;
        assert!((1.8..2.3).contains(&end), "{end}");
    }

    // The clock of a curve is that of its steps: Bird's scheme, which has
    // no error of the time step, is predicted to leave the exact answer at
    // every point, and the exact answer is e^{-t} at the time of the point,
    // to within what the times of the runs differ by.
    for zeta in [0.1, 0.3, 0.5] {
        for point in &curve(&result, "bird", Some(zeta), "beam").points {
            assert!((point.predicted.unwrap() - point.exact).abs() < 1e-12);
            assert!((point.exact / (-point.x).exp() - 1.0).abs() < 0.01);
        }
    }

    // Bird's scheme follows the exact answer, and Nanbu's at a step of a
    // half does not.
    let nanbu = curve(&result, "nanbu", Some(0.5), "beam")
        .points
        .last()
        .unwrap();
    assert!(errors_from(nanbu, nanbu.exact) < -8.0);
}

#[test]
fn test_3_the_relaxation_is_that_of_bobylev_and_of_krook_and_wu() {
    let result = ask(r#"{"test": 3, "particles": 20000, "runs": 48, "seed": 300, "time": 6}"#);
    assert_as_predicted(&result);
    assert_eq!(result.curves.len(), 24);

    for curve in &result.curves {
        // Every method starts from the same gases, which are the solution
        // at its start: a fourth moment of 12.6, and one particle in a
        // thousand faster than 3.5 thermal speeds.
        let start = &curve.points[0];
        assert_eq!(start.x, 0.0);
        let first_of_its_quantity = result
            .curves
            .iter()
            .find(|other| other.quantity == curve.quantity)
            .unwrap();
        assert_eq!(start.measured, first_of_its_quantity.points[0].measured);
        assert!(errors_from(start, start.exact).abs() <= WITHIN);
        if curve.quantity.contains("fourth") {
            assert!((start.exact - 12.6).abs() < 1e-12);
        } else {
            assert!((start.exact - 1.0436e-3).abs() < 1e-7);
        }
    }

    // The methods with no error of the time step, and the third order,
    // follow the exact solution in both quantities.
    for quantity in ["fourth", "faster"] {
        for (method, zeta) in [("bird", 0.5), ("hdsmc-3", 0.3), ("hdsmc-3", 0.1)] {
            for point in &curve(&result, method, Some(zeta), quantity).points {
                assert!(
                    errors_from(point, point.exact).abs() <= WITHIN,
                    "{method} at {zeta}, {quantity} at {}",
                    point.x
                );
            }
        }
    }

    // Nanbu's scheme at a step of a half is ahead of the solution: it
    // brings the fourth moment to equilibrium too fast.
    let nanbu = at(curve(&result, "nanbu", Some(0.5), "fourth"), 3.0);
    assert!(
        errors_from(nanbu, nanbu.exact) > 6.0,
        "{}",
        errors_from(nanbu, nanbu.exact)
    );
    assert!(nanbu.predicted.unwrap() > nanbu.exact);
}

#[test]
fn test_4_the_error_of_one_step_is_that_of_eq_34() {
    let result = ask(r#"{"test": 4, "particles": 20000, "runs": 400, "seed": 400}"#);
    assert_as_predicted(&result);
    assert_eq!(result.curves.len(), 12);

    let rates = [1.0, 0.5, 1.0 / 3.0, 1.0 / 3.0, 1.0 / 6.0];
    for curve in &result.curves {
        let zeta = curve.collision_fraction.unwrap();
        assert_eq!(curve.points.len(), 5);
        for (point, rate) in curve.points.iter().zip(rates) {
            assert_eq!(point.x, rate);
            // The error of the step is measured run by run.
            assert!((point.off.mean - (point.measured.mean - point.exact)).abs() < 1e-12);
            assert!((point.off.spread - point.measured.spread).abs() < 1e-12);
        }
        // The four quantities that relax at one rate: the exact answer is
        // e^{-νζ}, and the method leaves the series of it to its order.
        for (point, rate) in curve.points.iter().zip(rates).take(4) {
            let x: f64 = rate * zeta;
            assert!((point.exact - (-x).exp()).abs() < 1e-15);
            let series = match curve.method {
                Method::Nanbu => 1.0 - x,
                Method::HDsmc(2) => 1.0 - x + x * x / 2.0,
                Method::HDsmc(3) => 1.0 - x + x * x / 2.0 - x * x * x / 6.0,
                _ => (-x).exp(),
            };
            assert!((point.predicted.unwrap() - series).abs() < 1e-15);
        }
    }

    // At a step of a half the errors of Nanbu's scheme are seen in all
    // four, largest in the beam and smallest where the relaxation is
    // slowest, and the second order is seen in the beam and the stress.
    let nanbu = &curve(&result, "nanbu", Some(0.5), "step").points;
    for point in &nanbu[..4] {
        assert!(point.off.mean / point.off.error < -8.0);
    }
    assert!(nanbu[0].off.mean < nanbu[1].off.mean && nanbu[1].off.mean < nanbu[2].off.mean);
    let second = &curve(&result, "hdsmc-2", Some(0.5), "step").points;
    assert!(second[0].off.mean / second[0].off.error > 8.0);
    assert!(second[1].off.mean / second[1].off.error > 3.0);
    // Each order is nearer than the one before it.
    let third = &curve(&result, "hdsmc-3", Some(0.5), "step").points;
    assert!(nanbu[0].off.mean.abs() > 4.0 * second[0].off.mean.abs());
    assert!(second[0].off.mean.abs() > 4.0 * third[0].off.mean.abs());

    // The lines are Eq. (34) itself: the series less the exponential.
    let line = result
        .lines
        .iter()
        .find(|line| line.method == Some(Method::Nanbu) && line.collision_fraction == Some(0.5))
        .unwrap();
    let last = line.x.len() - 1;
    assert_eq!(line.x[0], 0.0);
    assert_eq!(line.y[0], 0.0);
    let x: f64 = line.x[last] * 0.5;
    assert!((line.y[last] - (1.0 - x - (-x).exp())).abs() < 1e-15);
    assert!(
        result
            .lines
            .iter()
            .all(|line| line.method != Some(Method::Bird))
    );
}

#[test]
fn test_4_the_tail_shows_the_error_of_nanbus_scheme_in_hundreds_of_runs() {
    // One step of a half adds some 60 fast particles to 50 000, and the
    // error of Nanbu's scheme in them is four, under a scatter of twenty:
    // it takes hundreds of runs to see. The third order is out by a
    // thousandth of that, which no number of runs shows.
    let result = ask(
        r#"{"test": 4, "runs": 1000, "methods": ["nanbu", "hdsmc-3"],
            "collision_fractions": [0.5]}"#,
    );
    let nanbu = &curve(&result, "nanbu", Some(0.5), "").points[4];
    assert_eq!(nanbu.quantity.as_deref(), Some("the fast particles"));
    assert_eq!(nanbu.measured.runs, 1000);
    assert!(errors_from(nanbu, nanbu.exact) > 4.5, "{nanbu:?}");
    assert!(errors_from(nanbu, nanbu.predicted.unwrap()).abs() < 4.0);
    let third = &curve(&result, "hdsmc-3", Some(0.5), "").points[4];
    assert!(errors_from(third, third.exact).abs() < 4.0, "{third:?}");
    let of_the_tail = &result.notes[1];
    assert!(
        of_the_tail.contains("stands clear of its scatter")
            && of_the_tail.ends_with("for Nanbu's scheme at a step of 0.5."),
        "{of_the_tail}"
    );
    // The runs of a page show the error of no method there.
    let of_a_page = ask(r#"{"test": 4}"#);
    assert!(of_a_page.notes[1].ends_with("below the scatter of these runs."));
}

#[test]
fn test_7_the_drift_of_argon_through_helium_dies_away_at_the_exact_rate() {
    let result = ask(r#"{"test": 7, "particles": 60000, "runs": 48, "seed": 700}"#);
    assert_as_predicted(&result);
    // The drift of each method at each step, and the rate of each method.
    assert_eq!(result.curves.len(), 12 + 4);
    let rate = result.parameters["rate_of_the_drift"];
    // In equal parts: half the collision rate of two unlike atoms.
    assert!((rate - 0.5 * result.parameters["rate_of_one_of_each"]).abs() < 1e-12);

    // Bird's scheme and the third order decay at the exact rate, at every
    // step.
    for method in ["bird", "hdsmc-3"] {
        for point in &curve(&result, method, None, "rate").points {
            assert!(
                errors_from(point, 1.0).abs() <= WITHIN,
                "{method} at {}: {} ± {}",
                point.x,
                point.measured.mean,
                point.measured.error
            );
        }
    }
    // Nanbu's scheme lets the drift die too fast, by the half of ν Δt and
    // more, and the second order too slowly, by a sixth of its square.
    let nanbu = at(curve(&result, "nanbu", None, "rate"), 0.5);
    assert!((nanbu.predicted.unwrap() - 1.1817).abs() < 1e-3);
    assert!(
        errors_from(nanbu, 1.0) > 20.0,
        "{}",
        errors_from(nanbu, 1.0)
    );
    let second = at(curve(&result, "hdsmc-2", None, "rate"), 0.5);
    assert!((second.predicted.unwrap() - 0.9825).abs() < 1e-3);
    assert!(
        errors_from(second, 1.0) < -4.0,
        "{}",
        errors_from(second, 1.0)
    );

    // Every method selects a pair in proportion to the bound of its two
    // gases, and its pairs are counted alike. For the same collisions
    // H-DSMC selects more pairs than Bird's scheme by what its levelling
    // adds: the rate of the argon over the mean rate, 1.2% in equal parts.
    let of_bird = &curve(&result, "bird", Some(0.3), "drift").counted;
    let of_the_third = &curve(&result, "hdsmc-3", Some(0.3), "drift").counted;
    let made = |counted: &hdsmc_tests::result::Counted| {
        (counted.collisions - counted.dummy_collisions) as f64
    };
    assert!((made(of_bird) / made(of_the_third) - 1.0).abs() < 0.01);
    assert_eq!(of_bird.dummy_collisions, 0);
    let more = of_the_third.collisions as f64 / of_bird.collisions as f64;
    assert!((more - 1.0124).abs() < 0.005, "{more}");
}

#[test]
fn test_14_each_method_goes_as_far_as_it_can() {
    let result = ask(r#"{"test": 14, "particles": 20000, "runs": 48, "seed": 1400}"#);
    assert_as_predicted(&result);

    let last = |method: &str| {
        curve(&result, method, None, "anisotropy")
            .points
            .last()
            .unwrap()
    };
    assert_eq!(last("nanbu").x, 1.0);
    assert_eq!(last("hdsmc-2").x, 2.0 / 3.0);
    assert_eq!(last("hdsmc-3").x, 0.5);
    assert_eq!(last("bird").x, 3.0);
    assert_eq!(last("exact-weights").x, 3.0);
    assert_eq!(result.curves.len(), 5);

    for curve in &result.curves {
        for point in &curve.points {
            // The exact relaxation, and equal work: ζ/2 pairs a particle.
            assert!((point.exact - (-point.x / 2.0).exp()).abs() < 1e-15);
            let pairs = point.pairs_for_each_particle.unwrap();
            assert!((pairs / (point.x / 2.0) - 1.0).abs() < 2e-3, "{pairs}");
        }
        assert!(curve.counted.cells_large_enough);
        assert_eq!(curve.longest_step, curve.method.longest_step());
    }

    // Bird's scheme and the exact weights have no error at any step, and
    // Nanbu's scheme at its longest has lost a tenth of the anisotropy.
    for method in ["bird", "exact-weights"] {
        for point in &curve(&result, method, None, "anisotropy").points {
            assert!((point.predicted.unwrap() - point.exact).abs() < 2e-6);
        }
    }
    assert!((last("nanbu").off.mean + 0.1065).abs() < 0.005);
    assert!(last("nanbu").off.mean / last("nanbu").off.error < -30.0);
    let second = last("hdsmc-2");
    assert!((second.predicted.unwrap() - (1.0 - 1.0 / 3.0 + 1.0 / 18.0)).abs() < 1e-15);
    assert!(second.off.mean / second.off.error > 3.0);
}
