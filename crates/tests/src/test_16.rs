//! Test 16: the exact weights in a flow.
//!
//! The first of the tests beyond the article (the build plan, Section 10,
//! step 9). The exact weights of Eq. (24), `e^{-ζ} (1 - e^{-ζ})^j`, are
//! the groups of H-DSMC with another table of probabilities: they have no
//! error of the time step in one cell (Test 14), and take a step of any
//! length. Here they are a fifth line of three flows, beside Bird's
//! scheme, Nanbu's and H-DSMC of the second and third order, and at steps
//! longer than any order can take:
//!
//! - the gas sheared between two walls, of Test 5, where the measurement
//!   is the viscosity;
//! - the gas between two cylinders, of Test 9, where it is the torque;
//! - the vortices between the same cylinders, of Test 11.
//!
//! The request says which, with `like_test`: 5, 9 or 11, and 5 if it says
//! nothing. The runs are those of that test, made by its own code with
//! the methods and the steps of this one, and the result is laid out as
//! that test lays it out.
//!
//! Against: Bird's scheme at the same step, and the viscosity of the step.
//! A collision step that leaves the share `r` of a stress gives the
//! viscosity `(x/2)(1 + r)/(1 - r)` times the true one
//! ([`crate::flow::coefficient_by_the_step`]). Bird's scheme and the
//! exact weights both leave `e^{-x}`, so the two are to agree at every
//! step, and both are to be off by what taking flight and collisions in
//! turn costs: `1 + x²/12` to its first term.
//!
//! # The cells
//!
//! The exact weights have many groups at a long step: 18 at `ζ = 0.6`
//! and 146 at `ζ = 2.4`, which are the steps of 0.5 and of 2 with room
//! for the densest cell. A group that holds a particle now and then cannot be filled as
//! the step asks, and the step counts it (the build plan, Section 11,
//! item 1). So the sheared gas has 2000 particles in a cell here, four
//! times those of Test 5, and the tally of each curve says whether that
//! was enough.

use crate::method::Method;
use crate::request::{Flow, Request};
use crate::result::TestResult;
use crate::{test_5, test_9, test_11};

pub const TITLE: &str = "The exact weights in a flow";
pub const GAS: &str = "Maxwell molecules, variable hard spheres";

/// The tests whose flows this one runs.
pub const FLOWS: [u32; 3] = [5, 9, 11];

/// The flow that is run if the request names none.
pub const FLOW: u32 = 5;

/// The five methods: the four of every comparison, and the exact weights.
pub fn methods() -> Vec<Method> {
    let mut methods = crate::request::methods_of_every_comparison();
    methods.push(Method::ExactWeights);
    methods
}

/// What the test runs with in the flow of the test `like`, unless the
/// request says otherwise. Nothing, if `like` is not one of [`FLOWS`].
///
/// The sheared gas has the three steps of every comparison and steps of
/// one and two mean collision times, in cells of 2000 particles. The two
/// flows between cylinders are as Tests 9 and 11 have them, with the
/// exact weights among the methods: their longer steps are asked for
/// with more particles (`results/make.sh`).
pub fn settings_like(like: u32) -> Option<Flow> {
    let given = match like {
        5 => Flow {
            particles: 400_000,
            collision_fractions: vec![0.1, 0.3, 0.5, 1.0, 2.0],
            // A wave of this length is a million particles here.
            wave_runs: 16,
            ..test_5::settings()
        },
        9 => test_9::settings(),
        11 => test_11::settings(),
        _ => return None,
    };
    Some(Flow {
        methods: methods(),
        ..given
    })
}

/// The flow that a request asks for.
pub(crate) fn like(request: &Request) -> Result<u32, String> {
    let like = request.like_test.unwrap_or(FLOW);
    if FLOWS.contains(&like) {
        Ok(like)
    } else {
        Err(format!(
            "Test 16 runs the flow of Test 5, 9 or 11, and not of Test {like}"
        ))
    }
}

/// The request of the test as it stands.
pub fn request() -> Request {
    let settings = settings_like(FLOW).expect("the flow of the test is one of its flows");
    Request {
        like_test: Some(FLOW),
        ..settings.as_request(16)
    }
}

pub fn run(request: &Request) -> Result<TestResult, String> {
    let like = like(request)?;
    let given = settings_like(like).expect("the flow was checked");
    let (mut result, of) = match like {
        5 => (test_5::run_with(request, given)?, test_5::TITLE),
        9 => (test_9::run_with(request, given)?, test_9::TITLE),
        _ => (test_11::run_with(request, given)?, test_11::TITLE),
    };
    result.test = 16;
    result.title = format!("{TITLE}: {}", lower_case_first(of));
    result
        .parameters
        .insert("like_test".to_string(), like as f64);
    result.notes.insert(
        0,
        format!(
            "This is the flow of Test {like}, made by the code of that test, with the exact \
             weights of Eq. (24) among the methods. The exact weights are cut at the group \
             above which a millionth of the particles would be at 1.2 times the step, and they \
             are held against Bird's scheme at the same step."
        ),
    );
    Ok(result)
}

/// The title of another test as it reads after a colon.
fn lower_case_first(title: &str) -> String {
    let mut letters = title.chars();
    match letters.next() {
        Some(first) => first.to_lowercase().chain(letters).collect(),
        None => String::new(),
    }
}
