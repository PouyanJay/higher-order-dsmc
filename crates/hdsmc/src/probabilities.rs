//! The probabilities of the groups.
//!
//! Within one collision step the particles fall into groups `f_0, ..., f_m`
//! by the collisions they carry, Eq. (15). A table of probabilities gives the
//! share of the particles that end the step in each group, for a collision
//! fraction `ζ = μ Δt / Kn`.
//!
//! Two tables are here: [`Series`], the method of order `m` of Eq. (22), and
//! [`Exact`], the weights of Eq. (24) that the series tends to.

use crate::math;

/// The shares of the groups at the end of one collision step.
pub trait Probabilities {
    /// The highest group, `m`. There are `m + 1` groups, `f_0` to `f_m`.
    fn highest_group(&self) -> usize;

    /// The longest step, as a collision fraction, at which every share is
    /// nonnegative and the shares can be read as probabilities.
    fn longest_step(&self) -> f64;

    /// Writes the share of each group at the collision fraction `zeta` into
    /// `shares`, which must hold `highest_group() + 1` numbers.
    ///
    /// Beyond [`longest_step`](Self::longest_step) a share may be negative.
    /// The values written are still those of the formula.
    fn fill(&self, zeta: f64, shares: &mut [f64]);

    /// The share of each group at the collision fraction `zeta`.
    fn shares(&self, zeta: f64) -> Vec<f64> {
        let mut shares = vec![0.0; self.highest_group() + 1];
        self.fill(zeta, &mut shares);
        shares
    }
}

/// A table behind a reference or in a box is a table, so that a table can
/// be chosen while the program runs.
impl<P: Probabilities + ?Sized> Probabilities for &P {
    fn highest_group(&self) -> usize {
        (**self).highest_group()
    }

    fn longest_step(&self) -> f64 {
        (**self).longest_step()
    }

    fn fill(&self, zeta: f64, shares: &mut [f64]) {
        (**self).fill(zeta, shares);
    }
}

impl<P: Probabilities + ?Sized> Probabilities for Box<P> {
    fn highest_group(&self) -> usize {
        (**self).highest_group()
    }

    fn longest_step(&self) -> f64 {
        (**self).longest_step()
    }

    fn fill(&self, zeta: f64, shares: &mut [f64]) {
        (**self).fill(zeta, shares);
    }
}

/// The probabilities of H-DSMC of order `m`, Eq. (22):
///
/// `a_j(ζ) = Σ_{k=j}^{m} c_kj ζ^k / k!`
///
/// They add up to one for every `ζ`, and are all nonnegative for
/// `ζ ≤ 2 / (m + 1)`, Eq. (25). Order 1 is Eq. (7): `1 - ζ` and `ζ`.
#[derive(Debug, Clone, PartialEq)]
pub struct Series {
    /// `coefficients[j][k - j]` is `c_kj / k!`, for `k = j, ..., m`.
    coefficients: Vec<Vec<f64>>,
}

impl Series {
    /// The table of the method of the given order.
    ///
    /// # Panics
    ///
    /// If `order` is zero.
    pub fn new(order: usize) -> Self {
        assert!(order >= 1, "the order of the method must be at least 1");

        let mut coefficients: Vec<Vec<f64>> = (0..=order)
            .map(|j| Vec::with_capacity(order + 1 - j))
            .collect();

        // `row[j]` holds `c_kj / k!` for the current `k`, starting at
        // `c_00 = 1`.
        let mut row = vec![0.0; order + 1];
        row[0] = 1.0;
        coefficients[0].push(1.0);

        for k in 1..=order {
            // The recursion of Eq. (19), `c_kj = j c_{k-1,j-1} - (j+1)
            // c_{k-1,j}`, divided by `k!`. Its two terms have the same sign,
            // so nothing cancels. Going down in `j` leaves `row[j - 1]` at
            // its value for `k - 1` until it has been used.
            for j in (0..=k).rev() {
                let from_the_group_below = if j > 0 { j as f64 * row[j - 1] } else { 0.0 };
                let out_of_this_group = (j + 1) as f64 * row[j];
                row[j] = (from_the_group_below - out_of_this_group) / k as f64;
                coefficients[j].push(row[j]);
            }
        }

        Self { coefficients }
    }

    /// The order of the method, `m`.
    pub fn order(&self) -> usize {
        self.coefficients.len() - 1
    }
}

impl Probabilities for Series {
    fn highest_group(&self) -> usize {
        self.order()
    }

    fn longest_step(&self) -> f64 {
        2.0 / (self.order() + 1) as f64
    }

    fn fill(&self, zeta: f64, shares: &mut [f64]) {
        assert_eq!(shares.len(), self.coefficients.len());

        let mut power = 1.0; // ζ^j
        for (share, coefficients) in shares.iter_mut().zip(&self.coefficients) {
            let polynomial = coefficients
                .iter()
                .rev()
                .fold(0.0, |sum, &c| sum * zeta + c);
            *share = power * polynomial;
            power *= zeta;
        }
    }
}

/// The exact weights of Eq. (24), cut off at a highest group `J`:
///
/// `a_j(ζ) = e^{-ζ} (1 - e^{-ζ})^j` for `j < J`
///
/// These are the weights that [`Series`] tends to as its order grows, and
/// those of the time relaxed methods. They are positive for every `ζ`.
///
/// The groups above `J` are not made. Their share, `(1 - e^{-ζ})^{J+1}`, is
/// given to the group `J`, so that the shares still add up to one. The
/// weights are exact only as far as that share is small, and it grows fast
/// with the step: 20 groups lose a millionth of the particles at `ζ = 0.73`
/// and a third of them at `ζ = 3`. [`Exact::lumped_share`] gives it, and
/// [`Exact::up_to`] sets `J` from the longest step to be taken.
#[derive(Debug, Clone, PartialEq)]
pub struct Exact {
    highest_group: usize,
}

impl Exact {
    /// The exact weights, cut off at the given group.
    ///
    /// # Panics
    ///
    /// If `highest_group` is zero.
    pub fn new(highest_group: usize) -> Self {
        assert!(highest_group >= 1, "the highest group must be at least 1");
        Self { highest_group }
    }

    /// The exact weights, cut off at the lowest group that keeps the share
    /// of [`Exact::lumped_share`] at or below `lumped_share` for every
    /// collision fraction up to `longest_step`.
    ///
    /// # Panics
    ///
    /// If `longest_step` is not a positive number, or `lumped_share` is not
    /// between 0 and 1.
    pub fn up_to(longest_step: f64, lumped_share: f64) -> Self {
        assert!(
            longest_step > 0.0 && longest_step.is_finite(),
            "the longest step must be positive"
        );
        assert!(
            lumped_share > 0.0 && lumped_share < 1.0,
            "the share to lump must be between 0 and 1"
        );
        // (1 - e^{-ζ})^{J+1} ≤ share, for the smallest J.
        let collided = -math::exp_m1(-longest_step);
        let groups = (math::ln(lumped_share) / math::ln(collided)).ceil();
        let mut highest_group = (groups as usize).max(2) - 1;
        // The logarithms may leave the count one short or one over.
        while Self::new(highest_group).lumped_share(longest_step) > lumped_share {
            highest_group += 1;
        }
        while highest_group > 1
            && Self::new(highest_group - 1).lumped_share(longest_step) <= lumped_share
        {
            highest_group -= 1;
        }
        Self::new(highest_group)
    }

    /// The share of the particles that belong to the groups above the cut
    /// and are given to the highest group instead, `(1 - e^{-ζ})^{J+1}`.
    pub fn lumped_share(&self, zeta: f64) -> f64 {
        let collided = -math::exp_m1(-zeta);
        math::pow(collided, (self.highest_group + 1) as f64)
    }
}

impl Probabilities for Exact {
    fn highest_group(&self) -> usize {
        self.highest_group
    }

    fn longest_step(&self) -> f64 {
        f64::INFINITY
    }

    fn fill(&self, zeta: f64, shares: &mut [f64]) {
        assert_eq!(shares.len(), self.highest_group + 1);

        let not_collided = math::exp(-zeta);
        let collided = -math::exp_m1(-zeta); // 1 - e^{-ζ}

        let mut power = 1.0; // (1 - e^{-ζ})^j
        for share in &mut shares[..self.highest_group] {
            *share = not_collided * power;
            power *= collided;
        }
        shares[self.highest_group] = power;
    }
}
