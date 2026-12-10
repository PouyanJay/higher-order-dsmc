//! The checks on the random numbers.

mod common;

use common::assert_close;
use hdsmc::random::Rng;
use hdsmc::vector::norm;

#[test]
fn the_generator_gives_the_published_stream() {
    // The first numbers of xoshiro256++ from the state 1, 2, 3, 4.
    let mut rng = Rng::from_state([1, 2, 3, 4]);
    let expected: [u64; 10] = [
        41943041,
        58720359,
        3588806011781223,
        3591011842654386,
        9228616714210784205,
        9973669472204895162,
        14011001112246962877,
        12406186145184390807,
        15849039046786891736,
        10450023813501588000,
    ];
    for number in expected {
        assert_eq!(rng.next_u64(), number);
    }
}

#[test]
fn a_seed_is_spread_by_split_mix_64() {
    // The first numbers of SplitMix64 from the seed 1234567.
    let state = [
        6457827717110365317,
        3203168211198807973,
        9817491932198370423,
        4593380528125082431,
    ];
    assert_eq!(Rng::new(1234567), Rng::from_state(state));
}

#[test]
fn the_same_seed_gives_the_same_stream_and_another_seed_another() {
    let mut a = Rng::new(42);
    let mut b = Rng::new(42);
    let mut c = Rng::new(43);
    let mut differs = false;
    for _ in 0..1000 {
        let number = a.next_u64();
        assert_eq!(number, b.next_u64());
        differs |= number != c.next_u64();
    }
    assert!(differs);
}

#[test]
fn a_uniform_number_is_in_the_unit_interval_and_spread_evenly() {
    let mut rng = Rng::new(1);
    let draws = 1_000_000;
    let (mut sum, mut sum_of_squares) = (0.0, 0.0);
    for _ in 0..draws {
        let u = rng.uniform();
        assert!((0.0..1.0).contains(&u));
        sum += u;
        sum_of_squares += u * u;
    }
    let mean = sum / f64::from(draws);
    let variance = sum_of_squares / f64::from(draws) - mean * mean;
    assert_close(mean, 0.5, 2e-3);
    assert_close(variance, 1.0 / 12.0, 1e-3);
}

#[test]
fn a_whole_number_is_below_its_bound_and_each_is_as_likely() {
    let mut rng = Rng::new(2);
    assert_eq!(rng.below(1), 0);

    for bound in [2_u64, 3, 7, 10, 1000] {
        let draws = 200_000 * bound.min(10);
        let mut seen = vec![0_u64; bound as usize];
        for _ in 0..draws {
            let number = rng.below(bound);
            assert!(number < bound);
            seen[number as usize] += 1;
        }
        let expected = draws as f64 / bound as f64;
        for count in seen {
            // Within six standard deviations of a count.
            assert_close(count as f64, expected, 6.0 * expected.sqrt());
        }
    }

    // A bound just over half the range of the generator, for which nearly
    // half of the draws are turned down and drawn again: the numbers must
    // still be spread evenly over it.
    let bound = (1_u64 << 63) + 12345;
    let draws = 400_000;
    let mut quarters = [0_u64; 4];
    for _ in 0..draws {
        let number = rng.below(bound);
        assert!(number < bound);
        quarters[(u128::from(number) * 4 / u128::from(bound)) as usize] += 1;
    }
    for count in quarters {
        assert_close(count as f64, 1e5, 6.0 * 75_000.0_f64.sqrt());
    }
}

#[test]
fn a_direction_has_length_one_and_no_axis_is_favoured() {
    let mut rng = Rng::new(3);
    let draws = 1_000_000;
    let mut sum = [0.0; 3];
    let mut sum_of_squares = [0.0; 3];
    let mut sum_of_products = [0.0; 3];
    for _ in 0..draws {
        let e = rng.direction();
        assert_close(norm(e), 1.0, 1e-14);
        for axis in 0..3 {
            sum[axis] += e[axis];
            sum_of_squares[axis] += e[axis] * e[axis];
            sum_of_products[axis] += e[axis] * e[(axis + 1) % 3];
        }
    }
    for axis in 0..3 {
        assert_close(sum[axis] / f64::from(draws), 0.0, 3e-3);
        assert_close(sum_of_squares[axis] / f64::from(draws), 1.0 / 3.0, 2e-3);
        assert_close(sum_of_products[axis] / f64::from(draws), 0.0, 2e-3);
    }
}

#[test]
fn a_normal_number_has_the_moments_of_the_normal_distribution() {
    let mut rng = Rng::new(4);
    let draws = 2_000_000;
    let mut moments = [0.0; 4];
    for _ in 0..draws {
        let x = rng.normal();
        moments[0] += x;
        moments[1] += x * x;
        moments[2] += x * x * x;
        moments[3] += x * x * x * x;
    }
    let moments = moments.map(|sum| sum / f64::from(draws));
    assert_close(moments[0], 0.0, 4e-3);
    assert_close(moments[1], 1.0, 6e-3);
    assert_close(moments[2], 0.0, 2e-2);
    assert_close(moments[3], 3.0, 4e-2);
}
