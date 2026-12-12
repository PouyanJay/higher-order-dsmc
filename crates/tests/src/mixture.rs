//! The mixture of the tests: argon and helium.
//!
//! The two gases are Maxwell molecules: the collision rate of a pair does
//! not depend on its relative speed, and the drift between the gases
//! decays at a rate that is known exactly (Section 3 of the build plan,
//! the method for a mixture). What is theirs is the masses, 39.948 and
//! 4.0026, and how often a pair of each kind meets: in the ratio of the
//! mean collision rates of the variable hard spheres of Bird's tables at
//! 200 K, the temperature of Test 12.
//!
//! # Units
//!
//! The number density of the two gases together is one, `kT` is one, the
//! unit of mass is the mean mass of a molecule in equal parts of the two,
//! and the unit of time is the mean time between the collisions of a
//! molecule in equal parts. Argon is gas 0 and helium gas 1.

use hdsmc::gas::{MaxwellMolecules, Mixture};
use hdsmc::math::pow;
use hdsmc::random::Rng;
use hdsmc::vector::Vector;

/// Argon, as the gas of a particle.
pub const ARGON: usize = 0;
/// Helium, as the gas of a particle.
pub const HELIUM: usize = 1;

/// The masses of an atom of argon and of helium, in atomic mass units.
pub const ATOMIC_MASSES: [f64; 2] = [39.948, 4.0026];

/// The diameters of argon and helium as variable hard spheres at 273 K,
/// in units of 10⁻¹⁰ m, and the exponents of their viscosities (Bird,
/// Molecular Gas Dynamics and the Direct Simulation of Gas Flows, 1994,
/// Appendix A).
pub const DIAMETERS: [f64; 2] = [4.17, 2.33];
pub const EXPONENTS: [f64; 2] = [0.81, 0.66];

/// The temperature at which the collision rates are taken, over the 273 K
/// of the diameters: 200 K, that of Test 12.
pub const TEMPERATURE: f64 = 200.0 / 273.0;

/// The masses of argon and helium, in the mean mass of the two.
pub fn masses() -> [f64; 2] {
    let mean = 0.5 * (ATOMIC_MASSES[0] + ATOMIC_MASSES[1]);
    ATOMIC_MASSES.map(|mass| mass / mean)
}

/// The collision rates of two atoms of argon, of one of each, and of two
/// of helium, `κ₁₁`, `κ₁₂` and `κ₂₂`, at unit number density.
///
/// The mean collision rate of a pair of variable hard spheres goes as
/// `d² (T/T_ref)^(1-ω) / √m_r`, with the mean of the two diameters and of
/// the two exponents for a pair of unlike atoms, and `m_r` the reduced
/// mass. The three are scaled so that a molecule in equal parts has one
/// collision in a unit of time on average: `(κ₁₁ + 2 κ₁₂ + κ₂₂) / 4 = 1`.
pub fn rates() -> [f64; 3] {
    let of = |a: usize, b: usize| {
        let diameter = 0.5 * (DIAMETERS[a] + DIAMETERS[b]);
        let exponent = 0.5 * (EXPONENTS[a] + EXPONENTS[b]);
        let reduced = ATOMIC_MASSES[a] * ATOMIC_MASSES[b] / (ATOMIC_MASSES[a] + ATOMIC_MASSES[b]);
        diameter * diameter * pow(TEMPERATURE, 1.0 - exponent) / reduced.sqrt()
    };
    let rates = [of(ARGON, ARGON), of(ARGON, HELIUM), of(HELIUM, HELIUM)];
    let mean = 0.25 * (rates[0] + 2.0 * rates[1] + rates[2]);
    rates.map(|rate| rate / mean)
}

/// Argon and helium as Maxwell molecules.
pub fn maxwell_molecules() -> Mixture<MaxwellMolecules> {
    let [alike_argon, unlike, alike_helium] = rates();
    Mixture::of_two(
        masses(),
        [
            MaxwellMolecules::new(alike_argon),
            MaxwellMolecules::new(alike_helium),
        ],
        MaxwellMolecules::new(unlike),
    )
}

/// The rate at which a molecule of each gas meets others, with the bound
/// of each pair its own, where argon is the share `argon` of the
/// molecules: `Σ_t x_t κ_st`, at unit number density.
pub fn rates_of_the_gases(argon: f64) -> [f64; 2] {
    let [alike_argon, unlike, alike_helium] = rates();
    [
        argon * alike_argon + (1.0 - argon) * unlike,
        argon * unlike + (1.0 - argon) * alike_helium,
    ]
}

/// The larger of [`rates_of_the_gases`]: the rate that sets the collision
/// fraction of H-DSMC, `ζ = μ Δt`.
pub fn rate_of_the_mixture(argon: f64) -> f64 {
    let [of_argon, of_helium] = rates_of_the_gases(argon);
    of_argon.max(of_helium)
}

/// The rate at which the drift between the two gases decays,
/// `κ₁₂ n (x₁ m₁ + x₂ m₂) / (m₁ + m₂)`, at unit number density.
pub fn rate_of_the_drift(argon: f64) -> f64 {
    let [first, second] = masses();
    rates()[1] * (argon * first + (1.0 - argon) * second) / (first + second)
}

/// The rate at which the temperatures of the two gases come together,
/// `2 κ₁₂ n m₁ m₂ / (m₁ + m₂)²`, at unit number density.
pub fn rate_of_the_temperatures() -> f64 {
    let [first, second] = masses();
    2.0 * rates()[1] * first * second / ((first + second) * (first + second))
}

/// The diffusion coefficient of the pair at unit temperature and number
/// density, `D₁₂ = kT / (n m_r κ₁₂)` with `m_r` the reduced mass: exact
/// for Maxwell molecules.
pub fn diffusion_coefficient() -> f64 {
    let [first, second] = masses();
    (first + second) / (first * second * rates()[1])
}

/// The rates at which the collisions bring down the stress of the two
/// gases, where argon is the share `argon` of the molecules, at unit
/// number density.
///
/// Write `σ_s` for the mean of `v_x v_y` over the molecules of the gas
/// `s`, or of any other part of `v v` that has no trace. A collision of
/// Maxwell molecules that scatter evenly leaves the pair the stress of
/// its centre of mass alone, and so, with `μ_t = m_t / (m_s + m_t)`,
///
/// ```text
/// dσ_s/dt = - Σ_t κ_st n_t [ μ_t (2 - μ_t) σ_s - μ_t² σ_t ] = - (A σ)_s.
/// ```
///
/// For one gas this is `dσ/dt = -(κ n / 2) σ`: the stress relaxes at half
/// the collision rate.
pub fn rates_of_the_stress(argon: f64) -> [[f64; 2]; 2] {
    let [alike_argon, unlike, alike_helium] = rates();
    let [first, second] = masses();
    let shares = [argon, 1.0 - argon];
    // The share of the mass of a pair of unlike atoms that each has.
    let of_the_pair = [first / (first + second), second / (first + second)];
    let alike = [alike_argon, alike_helium];
    let mut rates = [[0.0; 2]; 2];
    for gas in 0..2 {
        let other = 1 - gas;
        let part = of_the_pair[other];
        rates[gas][gas] =
            0.5 * alike[gas] * shares[gas] + unlike * shares[other] * part * (2.0 - part);
        rates[gas][other] = -unlike * shares[other] * part * part;
    }
    rates
}

/// `f(A) b` for a matrix of two rows whose two rates of decay are real
/// and apart, as those of [`rates_of_the_stress`] are: `f` is taken at
/// each of the two rates.
fn function_of(matrix: [[f64; 2]; 2], of: impl Fn(f64) -> f64, b: [f64; 2]) -> [f64; 2] {
    let trace = matrix[0][0] + matrix[1][1];
    let determinant = matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0];
    let apart = (trace * trace - 4.0 * determinant).max(0.0).sqrt();
    if apart <= 1e-12 * trace.abs() {
        // One rate: the matrix is that rate on its diagonal.
        let value = of(0.5 * trace);
        return [value * b[0], value * b[1]];
    }
    let rates = [0.5 * (trace + apart), 0.5 * (trace - apart)];
    let mut given = [0.0; 2];
    for which in 0..2 {
        // The part of `b` that decays at this rate: (A - λ' I) b / (λ - λ').
        let (rate, other) = (rates[which], rates[1 - which]);
        let value = of(rate) / (rate - other);
        for row in 0..2 {
            let mut part = -other * b[row];
            for column in 0..2 {
                part += matrix[row][column] * b[column];
            }
            given[row] += value * part;
        }
    }
    given
}

/// The viscosity of the mixture at unit temperature, where argon is the
/// share `argon` of the molecules.
///
/// In a sheared gas the flight of the molecules makes the stress of the
/// gas `s` anew at the rate `(kT / m_s)` times the shear, and the
/// collisions bring it down at the rates of [`rates_of_the_stress`]:
/// `η = kT Σ_s x_s m_s (A⁻¹ b)_s` with `b_s = 1 / m_s`. It does not
/// depend on the number density.
pub fn viscosity(argon: f64) -> f64 {
    viscosity_at_a_step(argon, |rate| 1.0 / rate)
}

/// The viscosity that a method has at the time step `time_step`, over
/// that of the mixture: each of the two rates `λ` at which the stress
/// decays is taken with what the method leaves at `λ Δt`
/// ([`crate::flow::coefficient_by_the_step`]). `time_step` is for unit
/// number density.
pub fn viscosity_by_the_step(method: crate::Method, argon: f64, time_step: f64) -> f64 {
    viscosity_at_a_step(argon, |rate| {
        crate::flow::coefficient_by_the_step(method, rate * time_step) / rate
    }) / viscosity(argon)
}

fn viscosity_at_a_step(argon: f64, of: impl Fn(f64) -> f64) -> f64 {
    let masses = masses();
    let made = function_of(
        rates_of_the_stress(argon),
        of,
        [1.0 / masses[0], 1.0 / masses[1]],
    );
    argon * masses[0] * made[0] + (1.0 - argon) * masses[1] * made[1]
}

/// What a step of a method leaves of the stress of the two gases: the
/// stresses `stress` of argon and of helium for each molecule, after a
/// step of the time `time_step` at unit number density.
pub fn stress_after_a_step(
    method: crate::Method,
    argon: f64,
    time_step: f64,
    stress: [f64; 2],
) -> [f64; 2] {
    function_of(
        rates_of_the_stress(argon),
        |rate| method.leaves(rate * time_step),
        stress,
    )
}

/// A cell of the two gases: `particles` in all, the share `argon` of them
/// argon and the argon first, each gas at the temperature of its place in
/// `temperatures` and with the drift of its place in `drifts` along the
/// first axis.
pub fn two_gases(
    particles: usize,
    argon: f64,
    temperatures: [f64; 2],
    drifts: [f64; 2],
    rng: &mut Rng,
) -> (Vec<Vector>, Vec<u8>) {
    let of_argon = ((particles as f64 * argon).round() as usize).min(particles);
    let masses = masses();
    let mut velocities = Vec::with_capacity(particles);
    let mut gases = Vec::with_capacity(particles);
    for particle in 0..particles {
        let gas = if particle < of_argon { ARGON } else { HELIUM };
        let spread = (temperatures[gas] / masses[gas]).sqrt();
        velocities.push([
            drifts[gas] + spread * rng.normal(),
            spread * rng.normal(),
            spread * rng.normal(),
        ]);
        gases.push(gas as u8);
    }
    (velocities, gases)
}

/// The mean velocity of each gas along the first axis.
pub fn drifts(velocities: &[Vector], gases: &[u8]) -> [f64; 2] {
    let mut sum = [0.0; 2];
    let mut count = [0.0; 2];
    for (velocity, &gas) in velocities.iter().zip(gases) {
        sum[gas as usize] += velocity[0];
        count[gas as usize] += 1.0;
    }
    [sum[0] / count[0], sum[1] / count[1]]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Method;
    use crate::method::Scheme;

    #[test]
    fn the_stress_of_the_two_gases_decays_as_their_rates_say() {
        // Each gas is wider along the first axis than along the others,
        // argon by more: after one step the stress of each is what the
        // method leaves of it, and each has been given some of the
        // other's.
        let (particles, argon) = (400_000, 0.3);
        let masses = masses();
        let gas = maxwell_molecules();
        let stress_of = |velocities: &[Vector], gases: &[u8]| {
            let mut sums = [0.0; 2];
            let mut counts = [0.0; 2];
            for (v, &gas) in velocities.iter().zip(gases) {
                sums[gas as usize] += v[0] * v[0] - 0.5 * (v[1] * v[1] + v[2] * v[2]);
                counts[gas as usize] += 1.0;
            }
            [sums[0] / counts[0], sums[1] / counts[1]]
        };
        for (method, time_step) in [
            (Method::Bird, 0.6),
            (Method::Nanbu, 0.6),
            (Method::HDsmc(2), 0.6),
            (Method::HDsmc(3), 0.45),
        ] {
            let mut rng = Rng::new(5);
            let (mut velocities, gases) =
                two_gases(particles, argon, [1.0, 1.0], [0.0, 0.0], &mut rng);
            for (velocity, &gas) in velocities.iter_mut().zip(&gases) {
                velocity[0] *= if gas == 0 { 1.5 } else { 1.2 };
            }
            let before = stress_of(&velocities, &gases);
            assert!(close(before[0], 1.25 / masses[0], 0.02 / masses[0]));
            Scheme::new(method, 1.0)
                .collide_a_mixture(&mut velocities, &gases, time_step, &gas, &mut rng)
                .unwrap();
            let after = stress_of(&velocities, &gases);
            let expected = stress_after_a_step(method, argon, time_step, before);
            for which in 0..2 {
                // The scatter of the mean of v² over the atoms of a gas.
                let scatter = 4.0 / masses[which] / (particles as f64 * 0.3).sqrt();
                assert!(
                    close(after[which], expected[which], scatter),
                    "{method}, gas {which}: {} against {}",
                    after[which],
                    expected[which]
                );
                // And it is not what was there before.
                assert!((after[which] - before[which]).abs() > 5.0 * scatter);
            }
        }
    }

    #[test]
    fn the_viscosity_of_the_mixture_is_that_of_one_gas_where_there_is_one() {
        let [alike_argon, _, alike_helium] = rates();
        // One gas of Maxwell molecules: kT over half its collision rate.
        assert!(close(viscosity(1.0), 2.0 / alike_argon, 1e-9));
        assert!(close(viscosity(0.0), 2.0 / alike_helium, 1e-9));
        // In equal parts the argon carries most of it.
        assert!(close(viscosity(0.5), 2.45, 0.01), "{}", viscosity(0.5));
        // A step changes it as it changes that of one gas: Nanbu's scheme
        // lowers it by half of the rate times the step, Bird's scheme
        // raises it by a twelfth of the square.
        let time_step = 0.4;
        let rate = 0.5 * alike_argon;
        assert!(close(
            viscosity_by_the_step(Method::Nanbu, 1.0, time_step),
            1.0 - 0.5 * rate * time_step,
            1e-9
        ));
        let mixed = viscosity_by_the_step(Method::Nanbu, 0.5, time_step);
        assert!(mixed < 1.0 && mixed > 0.9, "{mixed}");
        let of_bird = viscosity_by_the_step(Method::Bird, 0.5, time_step);
        assert!(of_bird > 1.0 && of_bird < 1.005, "{of_bird}");
        assert!(close(
            viscosity_by_the_step(Method::Bird, 0.5, 1e-6),
            1.0,
            1e-9
        ));
    }

    fn close(a: f64, b: f64, within: f64) -> bool {
        (a - b).abs() <= within
    }

    #[test]
    fn the_mixture_is_argon_and_helium() {
        let [argon, helium] = masses();
        assert!(close(argon + helium, 2.0, 1e-12));
        assert!(close(argon / helium, 9.9805, 1e-4));
        let [alike_argon, unlike, alike_helium] = rates();
        // A molecule in equal parts has one collision in a unit of time.
        assert!(close(
            0.25 * (alike_argon + 2.0 * unlike + alike_helium),
            1.0,
            1e-12
        ));
        // Two unlike atoms meet most often: helium is fast, and argon is
        // large.
        assert!(
            close(alike_argon / unlike, 0.719, 2e-3),
            "{alike_argon} {unlike}"
        );
        assert!(
            close(alike_helium / unlike, 0.677, 2e-3),
            "{alike_helium} {unlike}"
        );
        assert!(close(unlike, 1.178, 2e-3));
        // In equal parts the drift decays at half the rate of the unlike,
        // whatever the masses, and argon meets others a little more often.
        assert!(close(rate_of_the_drift(0.5), 0.5 * unlike, 1e-12));
        let [of_argon, of_helium] = rates_of_the_gases(0.5);
        assert!(of_argon > of_helium);
        assert!(close(rate_of_the_mixture(0.5), of_argon, 1e-12));
        assert!(close(of_argon, 1.0125, 2e-3), "{of_argon}");
        // D = kT (m₁ + m₂) / (m₁ m₂ κ₁₂).
        assert!(close(
            diffusion_coefficient(),
            2.0 / (argon * helium * unlike),
            1e-12
        ));
    }
}
