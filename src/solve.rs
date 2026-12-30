//! Least squares with the breakpoints given: the heights of the curve at them.
//!
//! The curve is a sum of "hat" functions, one for each breakpoint, so each point touches
//! two unknowns. Its rows are turned into a triangular system one at a time with Givens
//! rotations (Golub and Van Loan, "Matrix Computations", 4th ed., §5.1.8 and §5.3.3), which
//! keeps only that system in memory and does not square the condition number, as the
//! normal equations would.

use crate::data::Data;

/// The heights at `breaks` that fit the points best, and the sum of squared residuals,
/// in the scaled units of `data`. `None` if a height is not determined by the points.
// The names of the rotations, as in the book.
#[allow(clippy::many_single_char_names)]
pub(crate) fn heights(data: &Data, breaks: &[f64]) -> Option<(Vec<f64>, f64)> {
    let k = breaks.len() - 1;
    // The upper bidiagonal factor: diagonal, above it, and the rotated right-hand side.
    let mut diag = vec![0.0f64; k + 1];
    let mut upper = vec![0.0f64; k + 1];
    let mut rhs = vec![0.0f64; k + 1];
    let mut ssr = 0.0;
    let mut segment = 0;
    for (&x, &y) in data.x.iter().zip(&data.y) {
        while segment + 1 < k && x > breaks[segment + 1] {
            segment += 1;
        }
        let j = segment;
        let t = (x - breaks[j]) / (breaks[j + 1] - breaks[j]);
        // The row (1 − t, t) at columns j and j + 1, with y on the right.
        let mut row = [1.0 - t, t];
        let mut r = y;
        for col in [j, j + 1] {
            let (a, b) = (diag[col], row[0]);
            if b == 0.0 {
                row = [row[1], 0.0];
                continue;
            }
            let h = a.hypot(b);
            let (c, s) = (a / h, b / h);
            diag[col] = h;
            let above = upper[col];
            upper[col] = c * above + s * row[1];
            let rest = -s * above + c * row[1];
            let z = rhs[col];
            rhs[col] = c * z + s * r;
            r = -s * z + c * r;
            row = [rest, 0.0];
        }
        ssr += r * r;
    }
    let scale = diag.iter().fold(0.0f64, |m, &d| m.max(d.abs()));
    if diag.iter().any(|&d| d.abs() <= scale * 1e-13) {
        return None;
    }
    let mut h = vec![0.0; k + 1];
    for col in (0..=k).rev() {
        let next = if col < k {
            upper[col] * h[col + 1]
        } else {
            0.0
        };
        h[col] = (rhs[col] - next) / diag[col];
    }
    Some((h, ssr))
}
