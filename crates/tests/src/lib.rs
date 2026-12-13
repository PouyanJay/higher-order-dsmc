//! The tests of the article: H-DSMC beside Bird's DSMC and Nanbu's scheme.
//!
//! Section 3 of the article,
//! <https://pouyan.ai/publications/high-order-dsmc>, sets out fifteen
//! tests. Each is run here with the same methods and at the same steps,
//! and hands back its measurements with their spread, the exact answer
//! beside them, and what its collision steps counted. This crate is the
//! only part that knows both the solver and the baselines.
//!
//! The tests that are here, [`TESTS`], are all fifteen, and two beyond
//! the article, on what the method is for (the build plan, Section 10,
//! step 9):
//!
//! | Test | What | Module | Run |
//! |---|---|---|---|
//! | 1 | A beam into a gas at rest | [`test_1`] | in the browser |
//! | 2 | The same beam among hard spheres | [`test_2`] | in the browser |
//! | 3 | A relaxation known for all time | [`test_3`] | in the browser |
//! | 4 | One map of the error | [`test_4`] | in the browser |
//! | 5 | Viscosity: a gas sheared between two walls | [`test_5`] | ahead of time |
//! | 6 | Heat conduction between a hot and a cold wall | [`test_6`] | ahead of time |
//! | 7 | Diffusion: argon drifting through helium | [`test_7`] | in the browser |
//! | 8 | A beam through a slab of gas | [`test_8`] | in the browser |
//! | 9 | The torque between two cylinders | [`test_9`] | ahead of time |
//! | 10 | A wall set suddenly in motion | [`test_10`] | ahead of time |
//! | 11 | Vortices between two cylinders | [`test_11`] | ahead of time |
//! | 12 | A mixture spun up | [`test_12`] | ahead of time |
//! | 13 | Two gases left to mix | [`test_13`] | ahead of time |
//! | 14 | Longer and longer steps | [`test_14`] | in the browser |
//! | 15 | The same collisions, side by side | [`test_15`] | ahead of time |
//! | 16 | The exact weights in a flow | [`test_16`] | ahead of time |
//! | 17 | The time relaxed Monte Carlo method beside H-DSMC | [`test_17`] | ahead of time |
//! | 18 | A bound on the error of the time step | [`test_18`] | ahead of time |
//! | 19 | A plasma coming to rest | [`test_19`] | ahead of time |
//!
//! Tests 16 and 17 make the runs of earlier tests with other methods and
//! at longer steps: a request says which with `like_test`. Test 18
//! checks the bound of the error of a step that `error-bound.md` proves.
//!
//! What the tests of a flow share is in [`flow`]: the gases, the
//! number density that a cell is given, and what a time step does to a
//! coefficient of transport.
//!
//! A test is asked for with a [`Request`], of which only the number of the
//! test is needed, and gives a [`TestResult`]. Both are written as JSON,
//! [`run_json`], which is how a page asks and is answered, and
//! [`describe`] lists the tests with what each runs with.
//!
//! # The rules of every comparison
//!
//! - **Equal work.** Every method selects `N ζ / 2` pairs a step. The
//!   time relaxed method of Test 17 is the one exception: it makes fewer
//!   collisions and replaces particles, and the test counts both.
//! - **Runs.** Every number is the mean of several runs that differ only
//!   in their seed, and is given with its spread. Every method of a run
//!   starts from the same gas, and draws its collisions from a stream of
//!   its own.
//! - **Units.** The number density and the temperature are one, and the
//!   thermal speed is `√(kT/m)`. For Maxwell molecules the collision rate
//!   is one, so time is in mean collision times and the collision
//!   fraction of a step is its length.
//! - **The same result everywhere.** A request gives the same result, to
//!   the last digit, on a laptop and in a browser. Test 15 is the one
//!   exception: it measures time, which is of the machine.

pub mod exact;
pub mod flow;
pub mod gas;
pub mod method;
pub mod mixture;
pub mod parallel;
pub mod request;
pub mod result;
pub mod test_1;
pub mod test_10;
pub mod test_11;
pub mod test_12;
pub mod test_13;
pub mod test_14;
pub mod test_15;
pub mod test_16;
pub mod test_17;
pub mod test_18;
pub mod test_19;
pub mod test_2;
pub mod test_3;
pub mod test_4;
pub mod test_5;
pub mod test_6;
pub mod test_7;
pub mod test_8;
pub mod test_9;

pub use method::Method;
pub use request::Request;
pub use result::TestResult;

/// The tests that can be run.
pub const TESTS: [u32; 19] = [
    1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19,
];

/// The tests that are sized for a browser as they stand.
pub const BROWSER_TESTS: [u32; 7] = [1, 2, 3, 4, 7, 8, 14];

/// What a test of a flow runs with, when nothing else is asked for. Nothing, for a test of one cell.
fn flow_of(request: &Request) -> Option<request::Flow> {
    match request.test {
        5 => Some(test_5::settings()),
        6 => Some(test_6::settings()),
        8 => Some(test_8::settings()),
        9 => Some(test_9::settings()),
        10 => Some(test_10::settings()),
        11 => Some(test_11::settings()),
        12 => Some(test_12::settings()),
        13 => Some(test_13::settings()),
        16 => test_16::settings_like(test_16::like(request).ok()?),
        17 => (test_17::like(request).ok()? == 5).then(test_17::settings_of_the_flow),
        _ => None,
    }
}

/// What is to be said before a request is run: the methods whose cells
/// hold fewer particles on average than their order has room in. A run
/// is not refused for it: the number holds at the longest step only, and
/// what the collision steps count is the judge.
pub fn warnings(request: &Request) -> Vec<String> {
    let Some(Ok(flow)) = flow_of(request).map(|given| request.flow(given)) else {
        return Vec::new();
    };
    let particles_of_a_cell = flow.particles_of_a_cell();
    flow.methods
        .iter()
        .filter_map(|method| match method {
            Method::HDsmc(order) => {
                hdsmc::tally::check_particles(*order, particles_of_a_cell).err()
            }
            _ => None,
        })
        .map(|too_few| too_few.to_string())
        .collect()
}

/// Runs the test that the request asks for.
pub fn run(request: &Request) -> Result<TestResult, String> {
    let time_relaxed = |method: &Method| matches!(method, Method::TimeRelaxed(_));
    if request.methods.iter().flatten().any(time_relaxed)
        && TESTS.contains(&request.test)
        && !method::TAKE_THE_TIME_RELAXED_METHOD.contains(&request.test)
    {
        return Err(format!(
            "Test {} does not take the time relaxed method: Tests {:?} do",
            request.test,
            method::TAKE_THE_TIME_RELAXED_METHOD
        ));
    }
    match request.test {
        1 => test_1::run(request),
        2 => test_2::run(request),
        3 => test_3::run(request),
        4 => test_4::run(request),
        5 => test_5::run(request),
        6 => test_6::run(request),
        7 => test_7::run(request),
        8 => test_8::run(request),
        9 => test_9::run(request),
        10 => test_10::run(request),
        11 => test_11::run(request),
        12 => test_12::run(request),
        13 => test_13::run(request),
        14 => test_14::run(request),
        15 => test_15::run(request),
        16 => test_16::run(request),
        17 => test_17::run(request),
        18 => test_18::run(request),
        19 => test_19::run(request),
        other => Err(format!(
            "there is no test {other} to run: the tests are {TESTS:?}"
        )),
    }
}

/// A test that can be run: what it is, and the request that it runs with
/// when nothing else is asked for.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Described {
    /// The number of the test in the article.
    pub test: u32,
    /// The name of the test.
    pub title: String,
    /// The gas.
    pub gas: String,
    /// The request of the test, with nothing left out. A number that the
    /// test does not use, such as the speed of a beam in a test without
    /// one, is there all the same and changes nothing.
    pub request: Request,
    /// Whether the test as it stands is sized for a browser: it runs in
    /// about a second. The others are run ahead of time, and take minutes
    /// on a laptop.
    pub browser: bool,
}

/// The version of the code, and the tests that can be run.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Description {
    /// The version of the code.
    pub version: String,
    /// The tests.
    pub tests: Vec<Described>,
}

/// What can be run.
pub fn describe() -> Description {
    let described = |test: u32, title: &str, gas: &str, request: Request| Described {
        test,
        title: title.to_string(),
        gas: gas.to_string(),
        request,
        browser: BROWSER_TESTS.contains(&test),
    };
    let test = |test: u32, title: &str, gas: &str, settings: request::Settings| {
        described(test, title, gas, settings.as_request(test))
    };
    let flow = |test: u32, title: &str, gas: &str, settings: request::Flow| {
        described(test, title, gas, settings.as_request(test))
    };
    Description {
        version: env!("CARGO_PKG_VERSION").to_string(),
        tests: vec![
            test(1, test_1::TITLE, test_1::GAS, test_1::settings()),
            test(2, test_2::TITLE, test_2::GAS, test_2::settings()),
            test(3, test_3::TITLE, test_3::GAS, test_3::settings()),
            test(4, test_4::TITLE, test_4::GAS, test_4::settings()),
            flow(5, test_5::TITLE, test_5::GAS, test_5::settings()),
            flow(6, test_6::TITLE, test_6::GAS, test_6::settings()),
            test(7, test_7::TITLE, test_7::GAS, test_7::settings()),
            flow(8, test_8::TITLE, test_8::GAS, test_8::settings()),
            flow(9, test_9::TITLE, test_9::GAS, test_9::settings()),
            flow(10, test_10::TITLE, test_10::GAS, test_10::settings()),
            flow(11, test_11::TITLE, test_11::GAS, test_11::settings()),
            flow(12, test_12::TITLE, test_12::GAS, test_12::settings()),
            flow(13, test_13::TITLE, test_13::GAS, test_13::settings()),
            test(14, test_14::TITLE, test_14::GAS, test_14::settings()),
            described(15, test_15::TITLE, test_15::GAS, test_15::request()),
            described(16, test_16::TITLE, test_16::GAS, test_16::request()),
            described(17, test_17::TITLE, test_17::GAS, test_17::request()),
            test(18, test_18::TITLE, test_18::GAS, test_18::settings()),
            test(19, test_19::TITLE, test_19::GAS, test_19::settings()),
        ],
    }
}

/// Runs the test that a request written as JSON asks for, and writes the
/// answer as JSON: `{"ok": result}`, or `{"error": "why not"}`.
pub fn run_json(request: &str) -> String {
    let answer = serde_json::from_str::<Request>(request)
        .map_err(|unread| format!("the request cannot be read: {unread}"))
        .and_then(|request| run(&request));
    let answer = match &answer {
        Ok(result) => Answer::Ok(result),
        Err(why) => Answer::Error(why),
    };
    serde_json::to_string(&answer)
        .unwrap_or_else(|_| r#"{"error":"the result cannot be written"}"#.to_string())
}

/// The answer to a request, as it is written.
#[derive(serde::Serialize)]
#[serde(rename_all = "lowercase")]
enum Answer<'a> {
    Ok(&'a TestResult),
    Error(&'a str),
}

/// [`describe`], written as JSON.
pub fn describe_json() -> String {
    serde_json::to_string(&describe())
        .unwrap_or_else(|_| r#"{"version":"","tests":[]}"#.to_string())
}
