//! The points, sorted and scaled, with prefix sums that give the sums over any stretch.

use crate::Error;
use crate::dd::Dd;

/// The coefficients of the squared error of one line, as a function of its heights `u` at
/// its start and `v` at its end: `A u² + 2B uv + C v² − 2D u − 2E v + F`.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Line {
    pub(crate) a: f64,
    pub(crate) b: f64,
    pub(crate) c: f64,
    pub(crate) d: f64,
    pub(crate) e: f64,
    pub(crate) f: f64,
    /// `AC − B²`, which is `(n Σx² − (Σx)²) / w²` for a line of width `w` (Lagrange's
    /// identity), from the sums: as a difference of `AC` and `B²` it would lose its digits
    /// when the points are close together.
    pub(crate) det: f64,
}

/// Sums over the first points: count, x, x², y, xy and y².
#[derive(Clone, Copy, Debug, Default)]
struct Sums {
    x: Dd,
    xx: Dd,
    y: Dd,
    xy: Dd,
    yy: Dd,
}

/// The points sorted by x, scaled so that x runs from −1 to 1 and y lies in [−1, 1].
pub(crate) struct Data {
    pub(crate) x: Vec<f64>,
    pub(crate) y: Vec<f64>,
    /// The distinct values of x, scaled.
    pub(crate) distinct: Vec<f64>,
    /// The same, as they are in the data.
    pub(crate) distinct_raw: Vec<f64>,
    /// For each point, the index of its x in `distinct`.
    rank: Vec<usize>,
    /// For each distinct x, how many points have x up to it.
    pub(crate) ends: Vec<usize>,
    prefix: Vec<Sums>,
    /// The least and the greatest x.
    pub(crate) x_lo: f64,
    pub(crate) x_hi: f64,
    pub(crate) x_half: f64,
    /// y = `y_mid + y_half * scaled`.
    pub(crate) y_mid: f64,
    pub(crate) y_half: f64,
    /// The sum of the scaled y², for tolerances.
    pub(crate) yy: f64,
}

impl Data {
    // Equal means the same number here: one value of x, or no spread in y.
    #[allow(clippy::float_cmp, clippy::similar_names)]
    pub(crate) fn new(x: &[f64], y: &[f64]) -> Result<Self, Error> {
        if x.len() != y.len() {
            return Err(Error::Length {
                x: x.len(),
                y: y.len(),
            });
        }
        if let Some(index) = (0..x.len()).find(|&i| !x[i].is_finite() || !y[i].is_finite()) {
            return Err(Error::NotFinite { index });
        }
        let mut order: Vec<usize> = (0..x.len()).collect();
        order.sort_by(|&i, &j| x[i].total_cmp(&x[j]));
        let (x_min, x_max) = match (order.first(), order.last()) {
            (Some(&first), Some(&last)) => (x[first], x[last]),
            _ => (0.0, 0.0),
        };
        let (y_min, y_max) = y
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &v| {
                (lo.min(v), hi.max(v))
            });
        // Halves first, so that a range near f64::MAX does not overflow.
        let x_half = x_max / 2.0 - x_min / 2.0;
        let (y_mid, y_half) = if y.is_empty() || y_max == y_min {
            (y.first().copied().unwrap_or(0.0), 1.0)
        } else {
            // Half of a range of the least subnormals is nothing: the whole range is the
            // unit then.
            let half = y_max / 2.0 - y_min / 2.0;
            let half = if half > 0.0 { half } else { y_max - y_min };
            (y_min / 2.0 + y_max / 2.0, half)
        };
        let scale_x = |v: f64| {
            if x_half > 0.0 {
                to_scaled(v, x_min, x_half)
            } else {
                0.0
            }
        };
        let xs: Vec<f64> = order.iter().map(|&i| scale_x(x[i])).collect();
        let ys: Vec<f64> = order.iter().map(|&i| (y[i] - y_mid) / y_half).collect();
        // Two values of x that scale to the same number are one: a line between them would
        // have no width.
        let mut distinct: Vec<f64> = xs.clone();
        distinct.dedup();
        let mut rank = Vec::with_capacity(xs.len());
        for (i, &v) in xs.iter().enumerate() {
            let r = match rank.last() {
                Some(&r) if xs[i - 1] == v => r,
                Some(&r) => r + 1,
                None => 0,
            };
            rank.push(r);
        }
        let mut ends = vec![0; distinct.len()];
        let mut distinct_raw = vec![0.0; distinct.len()];
        for (i, &r) in rank.iter().enumerate().rev() {
            ends[r] = ends[r].max(i + 1);
            distinct_raw[r] = x[order[i]];
        }
        let mut prefix = Vec::with_capacity(xs.len() + 1);
        let mut s = Sums::default();
        prefix.push(s);
        for (&xv, &yv) in xs.iter().zip(&ys) {
            s.x = s.x + Dd::of(xv);
            s.xx = s.xx + Dd::product(xv, xv);
            s.y = s.y + Dd::of(yv);
            s.xy = s.xy + Dd::product(xv, yv);
            s.yy = s.yy + Dd::product(yv, yv);
            prefix.push(s);
        }
        Ok(Self {
            yy: s.yy.value(),
            x: xs,
            y: ys,
            distinct,
            distinct_raw,
            rank,
            ends,
            prefix,
            x_lo: x_min,
            x_hi: x_max,
            x_half,
            y_mid,
            y_half,
        })
    }

    /// `v` on the scale of the data.
    pub(crate) fn scale(&self, v: f64) -> f64 {
        if self.x_half > 0.0 {
            to_scaled(v, self.x_lo, self.x_half)
        } else {
            v - self.x_lo
        }
    }

    /// `v` back from the scale of the data.
    pub(crate) fn unscale(&self, v: f64) -> f64 {
        self.x_half.mul_add(v + 1.0, self.x_lo)
    }

    pub(crate) fn len(&self) -> usize {
        self.x.len()
    }

    /// How many points have x ≤ `at`.
    pub(crate) fn upto(&self, at: f64) -> usize {
        self.x.partition_point(|&v| v <= at)
    }

    /// How many distinct values of x are ≤ `at`, and < `at`.
    pub(crate) fn distinct_upto(&self, at: f64) -> (usize, usize) {
        (
            self.distinct.partition_point(|&v| v <= at),
            self.distinct.partition_point(|&v| v < at),
        )
    }

    /// The line from `start` to `end` over the points `from..to`, as `t = (x − start) /
    /// (end − start)` runs from 0 to 1: `A = Σ(1 − t)²`, `B = Σt(1 − t)`, `C = Σt²`,
    /// `D = Σy(1 − t)`, `E = Σyt` and `F = Σy²`.
    // The names of the formula, and counts far below 2^53.
    #[allow(clippy::many_single_char_names, clippy::cast_precision_loss)]
    pub(crate) fn line(&self, start: f64, end: f64, from: usize, to: usize) -> Line {
        let (p, q) = (self.prefix[from], self.prefix[to]);
        let n = Dd::of((to - from) as f64);
        let (sx, sxx) = (q.x - p.x, q.xx - p.xx);
        let (sy, sxy) = (q.y - p.y, q.xy - p.xy);
        let w = end - start;
        // Σ(x − s)(x − r) = Σx² − (s + r)Σx + s r n, each in double-double.
        let around = |s: f64, r: f64| sxx - sx * s - sx * r + n * s * r;
        let a = around(end, end).value() / (w * w);
        let c = around(start, start).value() / (w * w);
        let b = (Dd::of(0.0) - around(start, end)).value() / (w * w);
        let d = (sy * end - sxy).value() / w;
        let e = (sxy - sy * start).value() / w;
        // One distinct x or none: no slope to fit, and AC = B² exactly.
        let det = if to <= from || self.rank[to - 1] == self.rank[from] {
            0.0
        } else {
            let count = (to - from) as f64;
            ((sxx * count - sx.square()).value() / (w * w)).max(0.0)
        };
        Line {
            a,
            b,
            c,
            d,
            e,
            f: (q.yy - p.yy).value(),
            det,
        }
    }
}

/// From x to the scale where the data run from −1 to 1, counted from the least x: for
/// values close together, such as times in seconds, `v − lo` is exact, and the ends come to
/// −1 and 1 exactly. Halved first when the difference would overflow.
fn to_scaled(v: f64, lo: f64, half: f64) -> f64 {
    let gap = v - lo;
    if gap.is_finite() {
        gap / half - 1.0
    } else {
        (v / 2.0 - lo / 2.0) / half * 2.0 - 1.0
    }
}

#[cfg(test)]
mod tests {
    use super::Data;

    #[test]
    fn a_line_over_one_value_of_x_has_no_slope_to_fit() {
        // Many points at each x, with values that are not exact in binary.
        let x: Vec<f64> = (0..3000).map(|i| [0.1, 0.7, 2.3][i % 3]).collect();
        let y: Vec<f64> = (0..3000).map(|i| (f64::from(i) * 0.37).sin()).collect();
        let data = Data::new(&x, &y).unwrap();
        for (i, &at) in data.distinct.iter().enumerate() {
            let (from, to) = (if i == 0 { 0 } else { data.ends[i - 1] }, data.ends[i]);
            assert_eq!(data.line(at - 0.5, at + 0.25, from, to).det, 0.0);
        }
        // Over two values, (n Σx² − (Σx)²) / w².
        let (first, second) = (data.distinct[0], data.distinct[1]);
        let line = data.line(first, second, 0, data.ends[1]);
        // 1000 points at each: n Σx² − (Σx)² = 1000² (second − first)².
        assert!((line.det - 1e6).abs() <= 1e-9 * line.det, "{}", line.det);
    }
}
