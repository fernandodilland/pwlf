//! Double-double numbers: a pair of `f64` whose sum carries about 32 significant digits
//! (Dekker, "A floating-point technique for extending the available precision",
//! Numerische Mathematik 18, 1971). Sums of squares over a short stretch of data are
//! differences of long prefix sums, and in `f64` they would lose their digits.

use std::ops::{Add, Mul, Sub};

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct Dd {
    hi: f64,
    lo: f64,
}

/// `a + b` and its rounding error, exactly (Knuth, TAOCP vol. 2, §4.2.2).
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let v = s - a;
    (s, (a - (s - v)) + (b - v))
}

/// `a * b` and its rounding error, exactly, with a fused multiply-add.
fn two_prod(a: f64, b: f64) -> (f64, f64) {
    let p = a * b;
    (p, a.mul_add(b, -p))
}

fn renormal(hi: f64, lo: f64) -> Dd {
    let s = hi + lo;
    Dd {
        hi: s,
        lo: lo - (s - hi),
    }
}

impl Dd {
    pub(crate) fn of(value: f64) -> Self {
        Self { hi: value, lo: 0.0 }
    }

    /// `a * b`, exactly.
    pub(crate) fn product(a: f64, b: f64) -> Self {
        let (hi, lo) = two_prod(a, b);
        Self { hi, lo }
    }

    pub(crate) fn value(self) -> f64 {
        self.hi + self.lo
    }

    /// The square, to about the same digits: `(h + l)² = (h + l) h + l h + l²`, and `l²` is
    /// below them.
    pub(crate) fn square(self) -> Self {
        self * self.hi + Self::of(self.lo * self.hi)
    }
}

impl Add for Dd {
    type Output = Self;

    fn add(self, other: Self) -> Self {
        let (s, e) = two_sum(self.hi, other.hi);
        renormal(s, e + self.lo + other.lo)
    }
}

impl Sub for Dd {
    type Output = Self;

    fn sub(self, other: Self) -> Self {
        self + Self {
            hi: -other.hi,
            lo: -other.lo,
        }
    }
}

impl Mul<f64> for Dd {
    type Output = Self;

    fn mul(self, other: f64) -> Self {
        let (p, e) = two_prod(self.hi, other);
        renormal(p, self.lo.mul_add(other, e))
    }
}

#[cfg(test)]
mod tests {
    use super::Dd;

    #[test]
    fn keeps_what_f64_loses() {
        // (1e9 + 1)^2 - 1e18 = 2e9 + 1, which f64 cannot hold apart from 1e18.
        let big = 1e9 + 1.0;
        let square = Dd::product(big, big) - Dd::product(1e9, 1e9);
        assert_eq!(square.value(), 2e9 + 1.0);
        assert_ne!(big * big - 1e18, 2e9 + 1.0);
        let sum = Dd::of(1e16) + Dd::of(1.0) + Dd::of(1.0) - Dd::of(1e16);
        assert_eq!(sum.value(), 2.0);
        assert_eq!(
            (Dd::of(1e16) + Dd::of(1.0)) * 3.0 - Dd::of(3e16),
            Dd::of(3.0)
        );
        // (1e16 + 1)^2 − 1e32 = 2e16 + 1.
        let wide = Dd::of(1e16) + Dd::of(1.0);
        assert_eq!(
            (wide.square() - Dd::product(1e16, 1e16)).value(),
            2e16 + 1.0
        );
    }
}
