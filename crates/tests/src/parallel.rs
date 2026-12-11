//! Runs that do not depend on each other, made side by side.
//!
//! Every run draws from a stream of random numbers of its own, so the
//! results are the same however many are made at once, and in a browser,
//! where they are made one after the other.

/// What `run` gives for each of the jobs, in their order.
///
/// On a laptop the jobs are spread over its processors: as many at once as
/// it has, or as the variable `HDSMC_THREADS` of the environment says.
pub fn map<J: Sync, R: Send>(jobs: &[J], run: impl Fn(&J) -> R + Sync) -> Vec<R> {
    #[cfg(not(target_arch = "wasm32"))]
    {
        use std::sync::Mutex;
        use std::sync::atomic::{AtomicUsize, Ordering};

        let at_once = at_once().min(jobs.len());
        if at_once > 1 {
            let next = AtomicUsize::new(0);
            let results: Mutex<Vec<Option<R>>> = Mutex::new(jobs.iter().map(|_| None).collect());
            std::thread::scope(|scope| {
                for _ in 0..at_once {
                    scope.spawn(|| {
                        loop {
                            let job = next.fetch_add(1, Ordering::Relaxed);
                            if job >= jobs.len() {
                                break;
                            }
                            let result = run(&jobs[job]);
                            results.lock().expect("a run failed")[job] = Some(result);
                        }
                    });
                }
            });
            return results
                .into_inner()
                .expect("a run failed")
                .into_iter()
                .map(|result| result.expect("every job was run"))
                .collect();
        }
    }
    jobs.iter().map(run).collect()
}

#[cfg(not(target_arch = "wasm32"))]
fn at_once() -> usize {
    std::env::var("HDSMC_THREADS")
        .ok()
        .and_then(|threads| threads.parse::<usize>().ok())
        .filter(|&threads| threads > 0)
        .unwrap_or_else(|| std::thread::available_parallelism().map_or(1, usize::from))
}

#[cfg(test)]
mod tests {
    #[test]
    fn the_results_are_in_the_order_of_the_jobs() {
        let jobs: Vec<u64> = (0..1000).collect();
        let squares = super::map(&jobs, |job| job * job);
        assert_eq!(
            squares,
            jobs.iter().map(|job| job * job).collect::<Vec<_>>()
        );
        assert!(super::map(&[] as &[u64], |job| *job).is_empty());
    }
}
