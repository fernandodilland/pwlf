//! Fits a continuous piecewise linear function to data: a few lines joined end to end,
//! with the breakpoints where the least squares error is lowest.
//!
//! An independent implementation in Rust of the idea of
//! [pwlf](https://github.com/cjekel/piecewise_linear_fit_py) for Python, with another
//! method and no randomness. A dynamic program finds the best breakpoints among a grid of
//! positions exactly. Then the best curves on a coarser grid with each breakpoint in each
//! place it can be are refined: each breakpoint in turn goes to its best place between its
//! neighbours, found exactly, and those that end inside gaps between values of x are
//! settled together. The best curve of all is the answer.
//!
//! ```
//! // A reading that grows, then levels off at 4.
//! let x = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0];
//! let y = [0.0, 1.0, 2.0, 3.0, 4.0, 4.0, 4.0, 4.0];
//! let curve = pwlf::fit(&x, &y, 2)?;
//! assert!((curve.breaks()[1] - 4.0).abs() < 1e-9);
//! assert!((curve.predict(2.5) - 2.5).abs() < 1e-9);
//! assert!(curve.ssr() < 1e-20);
//! # Ok::<(), pwlf::Error>(())
//! ```

mod data;
mod dd;
mod envelope;
mod search;
mod solve;

use std::fmt;

use crate::data::Data;

/// Why a curve could not be fitted.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Error {
    /// `x` and `y` have different lengths.
    Length {
        /// The length of `x`.
        x: usize,
        /// The length of `y`.
        y: usize,
    },
    /// `x[index]` or `y[index]` is NaN or infinite.
    NotFinite {
        /// The first such index.
        index: usize,
    },
    /// No lines were asked for.
    NoSegments,
    /// Each line needs two distinct values of x, and the lines share their ends: `segments`
    /// lines need `segments + 1` distinct values.
    TooFewPoints {
        /// The distinct values of x in the data.
        distinct: usize,
        /// The lines asked for.
        segments: usize,
    },
    /// The breakpoints given are fewer than two, not finite, or not increasing.
    Breaks,
    /// The line from breakpoint `segment` to the next has fewer than two distinct values of
    /// x, the first and last lines counting those beyond the ends.
    EmptySegment {
        /// The index of the line, from 0.
        segment: usize,
    },
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Length { x, y } => write!(f, "x has {x} values and y has {y}"),
            Self::NotFinite { index } => write!(f, "x[{index}] or y[{index}] is not finite"),
            Self::NoSegments => f.write_str("at least one line is needed"),
            Self::TooFewPoints { distinct, segments } => write!(
                f,
                "{segments} lines need {} distinct values of x, and there are {distinct}",
                segments.saturating_add(1)
            ),
            Self::Breaks => {
                f.write_str("the breakpoints must be two or more, finite, and increasing")
            }
            Self::EmptySegment { segment } => write!(
                f,
                "line {segment} has fewer than two distinct values of x, so it is not determined"
            ),
        }
    }
}

impl std::error::Error for Error {}

/// A continuous piecewise linear function: the lines between consecutive breakpoints.
#[derive(Clone, Debug, PartialEq)]
pub struct Curve {
    breaks: Vec<f64>,
    heights: Vec<f64>,
    ssr: f64,
}

impl Curve {
    /// The breakpoints, increasing: the first and the last are the least and the greatest
    /// x, or those given to [`fit_with_breaks`].
    #[must_use]
    pub fn breaks(&self) -> &[f64] {
        &self.breaks
    }

    /// The value of the curve at each breakpoint.
    #[must_use]
    pub fn heights(&self) -> &[f64] {
        &self.heights
    }

    /// How many lines.
    #[must_use]
    pub fn segments(&self) -> usize {
        self.breaks.len() - 1
    }

    /// The slope of each line.
    #[must_use]
    pub fn slopes(&self) -> Vec<f64> {
        (0..self.segments())
            .map(|j| {
                (self.heights[j + 1] - self.heights[j]) / (self.breaks[j + 1] - self.breaks[j])
            })
            .collect()
    }

    /// Where each line, extended, crosses x = 0: `y = slope · x + intercept` on it. With x
    /// far from 0, such as times in seconds, prefer [`breaks`](Self::breaks) and
    /// [`heights`](Self::heights), which keep their digits.
    #[must_use]
    pub fn intercepts(&self) -> Vec<f64> {
        self.slopes()
            .iter()
            .enumerate()
            .map(|(j, slope)| slope.mul_add(-self.breaks[j], self.heights[j]))
            .collect()
    }

    /// The value at `x`. Before the first breakpoint and after the last, the first and the
    /// last lines go on. NaN for NaN.
    #[must_use]
    pub fn predict(&self, x: f64) -> f64 {
        let k = self.segments();
        let j = self.breaks[1..k].partition_point(|&b| b < x);
        let (b0, b1) = (self.breaks[j], self.breaks[j + 1]);
        let (h0, h1) = (self.heights[j], self.heights[j + 1]);
        (h1 - h0).mul_add((x - b0) / (b1 - b0), h0)
    }

    /// The sum of squared residuals over the points. It is infinite when that sum is
    /// larger than f64 can hold, which may happen with values of y past about 10¹⁵⁴; the
    /// curve is still right.
    #[must_use]
    pub fn ssr(&self) -> f64 {
        self.ssr
    }

    fn from_scaled(data: &Data, breaks: &[f64], heights: &[f64], ssr: f64) -> Self {
        let k = breaks.len() - 1;
        let breaks = breaks
            .iter()
            .enumerate()
            .map(|(i, &b)| match i {
                // The ends as they are in the data, not as scaled and back.
                0 => data.x_lo,
                i if i == k => data.x_hi,
                // At a value of x, that value, so that the points there are on both lines.
                _ => data
                    .distinct
                    .binary_search_by(|u| u.total_cmp(&b))
                    .map_or_else(|_| data.unscale(b), |i| data.distinct_raw[i]),
            })
            .collect();
        Self {
            breaks,
            heights: heights
                .iter()
                .map(|&h| data.y_half.mul_add(h, data.y_mid))
                .collect(),
            ssr: ssr * data.y_half * data.y_half,
        }
    }
}

/// How to search for the breakpoints.
///
/// ```
/// let x: Vec<f64> = (0..50).map(f64::from).collect();
/// let y: Vec<f64> = x.iter().map(|&v| (v - 20.0).abs()).collect();
/// // Breakpoints only at values of x, as they are.
/// let curve = pwlf::Search::new().between(0).refine(false).fit(&x, &y, 2)?;
/// assert_eq!(curve.breaks(), [0.0, 20.0, 49.0]);
/// # Ok::<(), pwlf::Error>(())
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Search {
    between: usize,
    max_positions: usize,
    refine: bool,
}

impl Default for Search {
    fn default() -> Self {
        Self::new()
    }
}

impl Search {
    /// Twenty positions between each two values of x, at most 1,000 positions, refined.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            between: 20,
            max_positions: 1000,
            refine: true,
        }
    }

    /// How many positions to try between each two consecutive values of x, evenly spaced,
    /// besides the values themselves. Fewer if they would pass
    /// [`max_positions`](Self::max_positions).
    #[must_use]
    pub const fn between(mut self, positions: usize) -> Self {
        self.between = positions;
        self
    }

    /// At most how many positions to try. The time grows with its square. With more
    /// distinct values of x than this, that many of them are tried, evenly by rank, and
    /// none between them.
    #[must_use]
    pub const fn max_positions(mut self, positions: usize) -> Self {
        self.max_positions = positions;
        self
    }

    /// Whether to refine the curve found on the grid, and others, with breakpoints anywhere.
    /// On by default; off, the curve is the best one whose breakpoints are positions of the
    /// grid, exactly.
    #[must_use]
    pub const fn refine(mut self, on: bool) -> Self {
        self.refine = on;
        self
    }

    /// The best curve of `segments` lines.
    ///
    /// # Errors
    ///
    /// If `x` and `y` differ in length, if a value is not finite, if `segments` is 0, or if
    /// there are fewer than `segments + 1` distinct values of x.
    pub fn fit(&self, x: &[f64], y: &[f64], segments: usize) -> Result<Curve, Error> {
        let data = Data::new(x, y)?;
        self.fit_data(&data, segments).map(|(curve, _)| curve)
    }

    /// The curve, and its error in the scale of the data inside.
    fn fit_data(&self, data: &Data, segments: usize) -> Result<(Curve, f64), Error> {
        if segments == 0 {
            return Err(Error::NoSegments);
        }
        let distinct = data.distinct.len();
        if distinct <= segments {
            return Err(Error::TooFewPoints { distinct, segments });
        }
        let max = self.max_positions.max(segments + 1);
        let breaks = search::search(data, self.between, max, segments, self.refine)
            .ok_or(Error::TooFewPoints { distinct, segments })?;
        let (heights, ssr) =
            solve::heights(data, &breaks).ok_or(Error::TooFewPoints { distinct, segments })?;
        Ok((Curve::from_scaled(data, &breaks, &heights, ssr), ssr))
    }

    /// Of the best curves of 1 to `max_segments` lines, the one with the least Bayesian
    /// information criterion, `n ln(ssr / n) + 2 k ln n` for `k` lines and `n` points
    /// (Schwarz, "Estimating the dimension of a model", Annals of Statistics 6(2), 1978),
    /// as `k` lines have `2k` parameters: `k + 1` heights and `k − 1` breakpoints. Curves
    /// past the number that the distinct values of x allow are not tried.
    ///
    /// # Errors
    ///
    /// As [`fit`](Self::fit), for one line, and [`Error::NoSegments`] if `max_segments`
    /// is 0.
    // Counts far below 2^53.
    #[allow(clippy::cast_precision_loss)]
    pub fn choose(&self, x: &[f64], y: &[f64], max_segments: usize) -> Result<Curve, Error> {
        let data = Data::new(x, y)?;
        let n = data.len() as f64;
        // The errors in the scale inside, which neither overflow nor vanish with very large
        // or very small values of y: the scale adds the same to the criterion of every
        // curve. An exact fit would have an error of 0, whose logarithm is −∞; rounding
        // leaves a little more. Errors below this floor count as exact.
        let floor = 1e-24 * data.yy + f64::MIN_POSITIVE;
        let mut best: Option<(f64, Curve)> = None;
        let last = max_segments.min(data.distinct.len().saturating_sub(1).max(1));
        for k in 1..=last {
            let (curve, ssr) = self.fit_data(&data, k)?;
            let bic = n * (ssr.max(floor) / n).ln() + 2.0 * k as f64 * n.ln();
            if best.as_ref().is_none_or(|(b, _)| bic < *b) {
                best = Some((bic, curve));
            }
        }
        // None only when no line was asked for.
        best.map(|(_, curve)| curve).ok_or(Error::NoSegments)
    }
}

/// The best curve of `segments` lines, searched with [`Search::new`].
///
/// # Errors
///
/// As [`Search::fit`].
pub fn fit(x: &[f64], y: &[f64], segments: usize) -> Result<Curve, Error> {
    Search::new().fit(x, y, segments)
}

/// The best curve whose breakpoints are `breaks`, increasing, the first and last included.
/// The points before the first and after the last are fitted by the first and last lines.
///
/// # Errors
///
/// If `x` and `y` differ in length, if a value is not finite, if `breaks` are fewer than
/// two, not finite or not increasing, or if a line has fewer than two distinct values of x.
pub fn fit_with_breaks(x: &[f64], y: &[f64], breaks: &[f64]) -> Result<Curve, Error> {
    let data = Data::new(x, y)?;
    if breaks.len() < 2
        || breaks.iter().any(|b| !b.is_finite())
        || breaks.windows(2).any(|pair| pair[0] >= pair[1])
    {
        return Err(Error::Breaks);
    }
    let scaled: Vec<f64> = breaks.iter().map(|&b| data.scale(b)).collect();
    // Breakpoints so close that they scale to the same number leave a line with no width.
    let flat = scaled.windows(2).position(|pair| pair[0] >= pair[1]);
    if let Some(segment) = flat.or_else(|| search::short(&data, &scaled)) {
        return Err(Error::EmptySegment { segment });
    }
    let (heights, ssr) =
        solve::heights(&data, &scaled).ok_or(Error::EmptySegment { segment: 0 })?;
    let mut curve = Curve::from_scaled(&data, &scaled, &heights, ssr);
    curve.breaks = breaks.to_vec();
    Ok(curve)
}
