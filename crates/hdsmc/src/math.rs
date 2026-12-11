//! The functions whose result is not fixed by the standard of floating point
//! arithmetic.
//!
//! Addition, multiplication, division and the square root give the same bits
//! on every platform. The exponential, the logarithm and the power do not:
//! the system's own versions may differ in the last bit between a laptop and
//! a browser, and one bit is enough to turn a random draw the other way. They
//! are taken from one implementation here, so that the same seed gives the
//! same result wherever the code runs. Nothing else in the crate may call the
//! versions of the standard library.

/// `e^x`.
pub fn exp(x: f64) -> f64 {
    libm::exp(x)
}

/// `e^x - 1`, accurate for a small `x`.
pub fn exp_m1(x: f64) -> f64 {
    libm::expm1(x)
}

/// The natural logarithm of `x`.
pub fn ln(x: f64) -> f64 {
    libm::log(x)
}

/// `x^y`.
pub fn pow(x: f64, y: f64) -> f64 {
    libm::pow(x, y)
}
