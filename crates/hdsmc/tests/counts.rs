//! The checks on the counts, Section 8 of the build plan.

use hdsmc::counts::{collisions_per_round, round_at_random};
use hdsmc::probabilities::{Exact, Probabilities, Series};

#[track_caller]
fn assert_close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{actual} is not within {tolerance} of {expected}"
    );
}

/// The particles that the counts leave in each group at the end of the step.
///
/// Round `k` puts `2 N_ck` particles into group `k`, and every round `l`
/// above it takes `(2 / l) N_cl` of them out again.
fn particles_left_in_each_group(particles: usize, counts: &[f64]) -> Vec<f64> {
    let highest_group = counts.len();
    (0..=highest_group)
        .map(|k| {
            let put_in = if k == 0 {
                particles as f64
            } else {
                2.0 * counts[k - 1]
            };
            let taken_out: f64 = (k + 1..=highest_group)
                .map(|l| 2.0 / l as f64 * counts[l - 1])
                .sum();
            put_in - taken_out
        })
        .collect()
}

#[test]
fn second_order_with_1000_particles_at_a_collision_fraction_of_0_3() {
    let shares = Series::new(2).shares(0.3);
    let counts = collisions_per_round(1000, &shares).unwrap();
    assert_eq!(counts.len(), 2);
    assert_close(counts[0], 105.0, 1e-10);
    assert_close(counts[1], 45.0, 1e-10);
}

#[test]
fn second_order_counts_as_the_article_writes_them() {
    let n = 20_000;
    for zeta in [0.05, 0.1, 0.3, 0.5, 0.6] {
        let counts = collisions_per_round(n, &Series::new(2).shares(zeta)).unwrap();
        assert_close(counts[0], n as f64 * (zeta - zeta * zeta) / 2.0, 1e-8);
        assert_close(counts[1], n as f64 * zeta * zeta / 2.0, 1e-8);
    }
}

#[test]
fn every_order_makes_the_same_number_of_collisions() {
    let n = 10_000;
    for m in 1..=8 {
        let series = Series::new(m);
        for tenths in 1..=10 {
            let zeta = series.longest_step() * f64::from(tenths) / 10.0;
            let counts = collisions_per_round(n, &series.shares(zeta)).unwrap();
            assert_eq!(counts.len(), m);
            assert!(counts.iter().all(|&count| count >= 0.0));
            assert_close(counts.iter().sum(), n as f64 * zeta / 2.0, 1e-8);
        }
    }
}

#[test]
fn the_counts_leave_each_group_with_its_share_of_the_particles() {
    let n = 10_000;
    for m in 1..=8 {
        let series = Series::new(m);
        for tenths in 1..=10 {
            let zeta = series.longest_step() * f64::from(tenths) / 10.0;
            let shares = series.shares(zeta);
            let counts = collisions_per_round(n, &shares).unwrap();
            let left = particles_left_in_each_group(n, &counts);
            for (left, share) in left.iter().zip(&shares) {
                assert_close(*left, n as f64 * share, 1e-8);
            }
        }
    }
}

#[test]
fn the_counts_serve_the_exact_weights_too() {
    let n = 10_000;
    let exact = Exact::new(12);
    for zeta in [0.3, 1.0, 2.0] {
        let shares = exact.shares(zeta);
        let counts = collisions_per_round(n, &shares).unwrap();
        let left = particles_left_in_each_group(n, &counts);
        for (left, share) in left.iter().zip(&shares) {
            assert_close(*left, n as f64 * share, 1e-8);
        }
    }
}

#[test]
fn a_step_that_is_too_long_is_refused() {
    // The third order takes a collision fraction of 0.5 at most.
    let error = collisions_per_round(1000, &Series::new(3).shares(0.6)).unwrap_err();
    assert_eq!(error.group, 2);
    assert!(error.share < 0.0);
}

#[test]
fn the_longest_step_itself_is_taken() {
    for m in 1..=8 {
        let series = Series::new(m);
        let shares = series.shares(series.longest_step());
        let counts = collisions_per_round(1000, &shares).unwrap();
        assert!(counts.iter().all(|&count| count >= 0.0));
    }
}

#[test]
fn a_whole_count_is_left_as_it_is() {
    for uniform in [0.0, 0.25, 0.999_999] {
        assert_eq!(round_at_random(0.0, uniform), 0);
        assert_eq!(round_at_random(45.0, uniform), 45);
    }
}

#[test]
fn a_count_is_rounded_up_as_often_as_its_fraction_says() {
    assert_eq!(round_at_random(7.3, 0.0), 8);
    assert_eq!(round_at_random(7.3, 0.299), 8);
    assert_eq!(round_at_random(7.3, 0.301), 7);
    assert_eq!(round_at_random(7.3, 0.999), 7);
}

#[test]
fn a_rounded_count_is_right_on_average() {
    let draws = 10_000;
    for count in [0.1, 0.5, 7.3, 104.75] {
        let sum: usize = (0..draws)
            .map(|i| round_at_random(count, (f64::from(i) + 0.5) / f64::from(draws)))
            .sum();
        assert_close(sum as f64 / f64::from(draws), count, 1e-3);
    }
}
