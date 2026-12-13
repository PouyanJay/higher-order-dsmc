//! Runs a test and writes its result as JSON.
//!
//! ```text
//! hdsmc-tests 1
//! hdsmc-tests 5 --gas hard-spheres --methods bird,hdsmc-2 --steps 0.1,0.3 \
//!     --seed 7 --runs 16 --out results/test-5-hard-spheres.json
//! hdsmc-tests 17 --like-test 5 --methods bird,trmc-2 --steps 1,2.5
//! hdsmc-tests 18 --methods hdsmc-3,hdsmc-4 --particles 1000000 --runs 1000
//! hdsmc-tests 19 --steps 0.1,0.05 --particles 100000 --runs 100
//! hdsmc-tests '{"test": 4, "runs": 64}'
//! ```
//!
//! The first argument is the number of a test, or a whole request as JSON.
//! After the number, every number of the request can be set by its name
//! with `--name value`, a list with commas between its items; `--steps`
//! are the collision fractions. `--out` names the file that the result is
//! written to: without it, it is written out.
//!
//! The runs of a test of a flow are spread over the processors of the
//! machine, as many at once as the variable `HDSMC_THREADS` says, or as
//! there are. The result does not depend on it.

use std::process::ExitCode;
use std::time::Instant;

use serde_json::{Map, Value};

/// The numbers of a request that are lists.
const LISTS: [&str; 7] = [
    "collision_fractions",
    "methods",
    "turns",
    "wall_temperatures",
    "radii",
    "wall_speeds",
    "processors",
];

fn usage() -> ExitCode {
    eprintln!(
        "give the number of a test, or a request as JSON: the tests are {:?}\n\
         after the number of a test: --methods bird,nanbu,hdsmc-2,exact-weights,trmc-2 \
         --steps 0.1,0.3 --seed 1 --runs 8 and any other number of the request by its name, \
         and --out file",
        hdsmc_tests::TESTS
    );
    ExitCode::FAILURE
}

/// One value as it is written on the command line: a number or another
/// piece of JSON where it reads as one, and else a word.
fn value_of(written: &str) -> Value {
    serde_json::from_str(written).unwrap_or_else(|_| Value::String(written.to_string()))
}

/// The request that the arguments ask for, as JSON, and the file to write
/// the result to.
fn request_of(arguments: &[String]) -> Result<(String, Option<String>), String> {
    let (first, options) = arguments.split_first().ok_or("no test is asked for")?;
    let mut out = None;
    let mut request = match first.parse::<u32>() {
        // A bare number is the test of that number, as it stands.
        Ok(test) => Map::from_iter([("test".to_string(), Value::from(test))]),
        Err(_) => match serde_json::from_str::<Value>(first) {
            Ok(Value::Object(request)) => request,
            _ => {
                return Err(format!(
                    "{first} is neither the number of a test nor a request"
                ));
            }
        },
    };
    let mut set = false;
    let mut options = options.iter();
    while let Some(option) = options.next() {
        let name = option
            .strip_prefix("--")
            .ok_or_else(|| format!("{option} is not an option: an option begins with --"))?
            .replace('-', "_");
        let written = options
            .next()
            .ok_or_else(|| format!("--{name} is given no value"))?;
        if name == "out" {
            out = Some(written.clone());
            continue;
        }
        let name = if name == "steps" {
            "collision_fractions".to_string()
        } else {
            name
        };
        let value = if LISTS.contains(&name.as_str()) && !written.trim_start().starts_with('[') {
            Value::Array(written.split(',').map(value_of).collect())
        } else {
            value_of(written)
        };
        request.insert(name, value);
        set = true;
    }
    if set || first.parse::<u32>().is_ok() {
        Ok((Value::Object(request).to_string(), out))
    } else {
        // A request that no option adds to is run as it is written.
        Ok((first.clone(), out))
    }
}

fn main() -> ExitCode {
    let arguments: Vec<String> = std::env::args().skip(1).collect();
    let (request, out) = match request_of(&arguments) {
        Ok(asked) => asked,
        Err(why) => {
            eprintln!("{why}");
            return usage();
        }
    };
    if let Ok(request) = serde_json::from_str::<hdsmc_tests::Request>(&request) {
        for warning in hdsmc_tests::warnings(&request) {
            eprintln!("warning: {warning}");
        }
    }
    let started = Instant::now();
    let answer = hdsmc_tests::run_json(&request);
    let ok = answer.starts_with("{\"ok\"");
    match out {
        Some(file) if ok => {
            if let Err(why) = std::fs::write(&file, format!("{answer}\n")) {
                eprintln!("the result cannot be written to {file}: {why}");
                return ExitCode::FAILURE;
            }
            eprintln!(
                "{file} written, in {:.0} seconds",
                started.elapsed().as_secs_f64()
            );
        }
        _ => println!("{answer}"),
    }
    if ok {
        ExitCode::SUCCESS
    } else {
        ExitCode::FAILURE
    }
}
