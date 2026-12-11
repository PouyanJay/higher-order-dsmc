//! Runs a test and writes its result as JSON.
//!
//! ```text
//! cargo run --release -p hdsmc-tests -- 1
//! cargo run --release -p hdsmc-tests -- '{"test": 4, "runs": 64}'
//! ```

use std::process::ExitCode;

fn main() -> ExitCode {
    let Some(asked) = std::env::args().nth(1) else {
        eprintln!(
            "give the number of a test, or a request as JSON: the tests are {:?}",
            hdsmc_tests::TESTS
        );
        return ExitCode::FAILURE;
    };
    // A bare number is the test of that number, as it stands.
    let request = match asked.parse::<u32>() {
        Ok(test) => format!("{{\"test\":{test}}}"),
        Err(_) => asked,
    };
    let answer = hdsmc_tests::run_json(&request);
    println!("{answer}");
    if answer.starts_with("{\"ok\"") {
        ExitCode::SUCCESS
    } else {
        ExitCode::FAILURE
    }
}
