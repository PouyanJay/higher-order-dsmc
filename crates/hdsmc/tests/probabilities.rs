//! The checks on the probabilities, Section 8 of the build plan.

use hdsmc::probabilities::{Exact, Probabilities, Series};

/// Collision fractions to check a formula at, inside and outside the range
/// in which the shares are probabilities.
const ZETAS: [f64; 7] = [0.0, 0.05, 0.1, 0.3, 0.5, 0.8, 1.2];

#[track_caller]
fn assert_close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{actual} is not within {tolerance} of {expected}"
    );
}

fn binomial(n: u32, k: u32) -> i128 {
    (0..k).fold(1, |b, i| b * i128::from(n - i) / i128::from(i + 1))
}

/// The coefficient `c_kj` as the closed form of Eq. (21) reads.
fn c(k: u32, j: u32) -> i128 {
    let sum: i128 = (0..=j)
        .map(|i| {
            let sign = if i.is_multiple_of(2) { 1 } else { -1 };
            sign * binomial(j, i) * i128::from(i + 1).pow(k)
        })
        .sum();
    if k.is_multiple_of(2) { sum } else { -sum }
}

fn factorial(k: u32) -> f64 {
    (1..=k).map(f64::from).product()
}

/// The share of group `j` in the method of order `m`, as Eqs. (21) and (22)
/// read.
fn share_by_the_closed_form(m: u32, j: u32, zeta: f64) -> f64 {
    (j..=m)
        .map(|k| c(k, j) as f64 * zeta.powi(k as i32) / factorial(k))
        .sum()
}

#[test]
fn order_1_is_eq_7() {
    for zeta in ZETAS {
        let a = Series::new(1).shares(zeta);
        assert_eq!(a.len(), 2);
        assert_close(a[0], 1.0 - zeta, 1e-15);
        assert_close(a[1], zeta, 1e-15);
    }
}

#[test]
fn order_2_polynomials() {
    for zeta in ZETAS {
        let z = zeta;
        let a = Series::new(2).shares(z);
        assert_eq!(a.len(), 3);
        assert_close(a[0], 1.0 - z + z * z / 2.0, 1e-14);
        assert_close(a[1], z - 1.5 * z * z, 1e-14);
        assert_close(a[2], z * z, 1e-14);
    }
}

#[test]
fn order_3_polynomials() {
    for zeta in ZETAS {
        let z = zeta;
        let (z2, z3) = (z * z, z * z * z);
        let a = Series::new(3).shares(z);
        assert_eq!(a.len(), 4);
        assert_close(a[0], 1.0 - z + z2 / 2.0 - z3 / 6.0, 1e-14);
        assert_close(a[1], z - 1.5 * z2 + 7.0 / 6.0 * z3, 1e-14);
        assert_close(a[2], z2 - 2.0 * z3, 1e-14);
        assert_close(a[3], z3, 1e-14);
    }
}

#[test]
fn order_4_at_a_collision_fraction_of_0_3() {
    let a = Series::new(4).shares(0.3);
    // The build plan gives these to five decimals. The share of group 2 is
    // 0.052875, half way between two of them, so the tolerance is a little
    // over half a unit of the last decimal.
    let expected = [0.74084, 0.19144, 0.05288, 0.00675, 0.00810];
    assert_eq!(a.len(), expected.len());
    for (share, expected) in a.iter().zip(expected) {
        assert_close(*share, expected, 5.1e-6);
    }

    // And in full, from the polynomials of Eq. (28).
    let exactly = [0.7408375, 0.1914375, 0.052875, 0.00675, 0.0081];
    for (share, exactly) in a.iter().zip(exactly) {
        assert_close(*share, exactly, 1e-15);
    }
}

#[test]
fn the_recursion_of_eq_19_gives_the_closed_form_of_eq_21() {
    for m in 1..=8 {
        let series = Series::new(m as usize);
        for zeta in ZETAS {
            let a = series.shares(zeta);
            for j in 0..=m {
                let expected = share_by_the_closed_form(m, j, zeta);
                assert_close(a[j as usize], expected, 1e-11);
            }
        }
    }
}

#[test]
fn the_shares_add_up_to_one() {
    for m in 1..=8 {
        let series = Series::new(m);
        for zeta in ZETAS {
            let sum: f64 = series.shares(zeta).iter().sum();
            assert_close(sum, 1.0, 1e-11);
        }
    }
}

#[test]
fn the_first_share_is_the_series_of_the_exponential_and_the_last_a_power() {
    for m in 1..=8 {
        let series = Series::new(m);
        for zeta in ZETAS {
            let a = series.shares(zeta);
            let exponential: f64 = (0..=m as u32)
                .map(|k| (-zeta).powi(k as i32) / factorial(k))
                .sum();
            assert_close(a[0], exponential, 1e-13);
            assert_close(a[m], zeta.powi(m as i32), 1e-13);
        }
    }
}

#[test]
fn the_share_of_the_group_before_the_last() {
    for m in 1..=8 {
        let series = Series::new(m);
        for zeta in ZETAS {
            let a = series.shares(zeta);
            let expected = zeta.powi(m as i32 - 1) * (1.0 - (m + 1) as f64 / 2.0 * zeta);
            assert_close(a[m - 1], expected, 1e-12);
        }
    }
}

#[test]
fn the_shares_are_nonnegative_exactly_up_to_the_longest_step() {
    for m in 1..=8 {
        let series = Series::new(m);
        let longest = series.longest_step();
        assert_close(longest, 2.0 / (m + 1) as f64, 1e-15);

        for i in 0..=1000 {
            let zeta = longest * f64::from(i) / 1000.0;
            for (j, share) in series.shares(zeta).iter().enumerate() {
                assert!(
                    *share >= -1e-14,
                    "order {m}, ζ = {zeta}: the share of group {j} is {share}"
                );
            }
        }

        for beyond in [1.001, 1.01, 1.1] {
            let shares = series.shares(longest * beyond);
            assert!(
                shares.iter().any(|&share| share < 0.0),
                "order {m}: no share is negative at {beyond} times the longest step"
            );
        }
    }
}

#[test]
fn the_shares_tend_to_the_exact_weights_as_the_order_grows() {
    let zeta = 0.3;
    let exact = Exact::new(30).shares(zeta);

    // The error of each of the first groups falls as the order grows, for as
    // long as it is above the rounding of the arithmetic.
    for (j, exact) in exact.iter().enumerate().take(4) {
        let errors: Vec<f64> = [4, 6, 8, 10]
            .iter()
            .map(|&m| (Series::new(m).shares(zeta)[j] - exact).abs())
            .collect();
        assert!(
            errors.windows(2).all(|pair| pair[1] < pair[0]),
            "group {j}: the errors {errors:?} do not fall"
        );
    }

    // At a high order nothing is left of it.
    let series = Series::new(30).shares(zeta);
    for (series, exact) in series.iter().zip(&exact).take(4) {
        assert_close(*series, *exact, 1e-12);
    }
}

#[test]
fn the_exact_weights_at_a_collision_fraction_of_0_3() {
    // The article, under Eq. (24): 74.1%, 19.2%, 5.0% and 1.3%.
    let a = Exact::new(30).shares(0.3);
    for (share, expected) in a.iter().zip([0.741, 0.192, 0.050, 0.013]) {
        assert_close(*share, expected, 5e-4);
    }
}

#[test]
fn the_exact_weights_are_eq_24_below_the_cut_and_add_up_to_one() {
    for highest_group in [1, 2, 5, 30] {
        let exact = Exact::new(highest_group);
        assert!(exact.longest_step().is_infinite());

        for zeta in [0.0, 0.1, 0.5, 1.0, 2.0, 5.0] {
            let a = exact.shares(zeta);
            assert_eq!(a.len(), highest_group + 1);

            let not_collided = (-zeta).exp();
            for (j, share) in a.iter().enumerate().take(highest_group) {
                let expected = not_collided * (1.0 - not_collided).powi(j as i32);
                assert_close(*share, expected, 1e-14);
            }
            assert!(a.iter().all(|&share| share >= 0.0));
            assert_close(a.iter().sum(), 1.0, 1e-14);
        }
    }
}

#[test]
fn the_share_that_the_cut_lumps_is_computed_and_grows_with_the_step() {
    let exact = Exact::new(20);
    for zeta in [0.1, 0.73, 1.5, 3.0] {
        let shares = exact.shares(zeta);
        let collided = 1.0 - (-zeta).exp();
        // The last group holds its own share and that of every group above.
        assert_close(
            shares[20],
            (-zeta).exp() * collided.powi(20) + exact.lumped_share(zeta),
            1e-14,
        );
        assert_close(exact.lumped_share(zeta), collided.powi(21), 1e-14);
    }
    // The figures of the documentation: a millionth at 0.73, a third at 3.
    assert_close(exact.lumped_share(0.73) / 1e-6, 1.0, 0.1);
    assert_close(exact.lumped_share(3.0), 0.342, 1e-3);
}

#[test]
fn the_cut_is_set_from_the_longest_step_and_the_share_to_lump() {
    for longest_step in [0.1, 0.5, 1.0, 3.0, 5.0] {
        for lumped_share in [1e-3, 1e-6, 1e-9] {
            let exact = Exact::up_to(longest_step, lumped_share);
            let highest_group = exact.highest_group();
            // The lowest cut that lumps no more than asked.
            assert!(exact.lumped_share(longest_step) <= lumped_share);
            assert!(
                highest_group == 1
                    || Exact::new(highest_group - 1).lumped_share(longest_step) > lumped_share
            );
            // A shorter step lumps less.
            assert!(exact.lumped_share(0.5 * longest_step) < lumped_share);
        }
    }
    // A step of three mean collision times needs hundreds of groups.
    assert_eq!(Exact::up_to(3.0, 1e-6).highest_group(), 270);
}

#[test]
fn the_exact_weights_leave_the_anisotropy_of_the_collision_equation() {
    // The anisotropy of the group j is C(2j, j) / 4^j of that of the gas,
    // Eq. (31), and the exact weights add these up to e^{-ζ/2}, but for
    // what the cut lumps.
    for zeta in [0.1, 0.5, 1.0, 3.0] {
        for lumped_share in [1e-3, 1e-9] {
            let exact = Exact::up_to(zeta, lumped_share);
            let mut of_group = 1.0;
            let mut left = 0.0;
            for (j, share) in exact.shares(zeta).iter().enumerate() {
                if j > 0 {
                    of_group *= (2 * j - 1) as f64 / (2 * j) as f64;
                }
                left += share * of_group;
            }
            assert_close(left, (-zeta / 2.0).exp(), lumped_share);
        }
    }
}
