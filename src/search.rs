//! The best breakpoints among a grid of positions, by dynamic programming, and then moved
//! between their neighbours on the grid.

use crate::data::{Data, Line};
use crate::envelope::{self, Parabola};
use crate::solve;

/// The positions to try, scaled: every distinct x, and `between` evenly spaced ones in each
/// gap, or, with more distinct x than `max`, `max` of them evenly by rank.
// Counts far below 2^53.
#[allow(clippy::cast_precision_loss)]
pub(crate) fn grid(data: &Data, between: usize, max: usize) -> Vec<f64> {
    let u = &data.distinct;
    let d = u.len();
    if d < 2 {
        return u.clone();
    }
    if d > max {
        let max = max.max(2);
        let mut picked: Vec<f64> = (0..max).map(|i| u[i * (d - 1) / (max - 1)]).collect();
        picked.dedup();
        return picked;
    }
    let between = between.min((max - 1) / (d - 1) - 1);
    let mut grid = Vec::with_capacity((d - 1) * (between + 1) + 1);
    for pair in u.windows(2) {
        grid.push(pair[0]);
        let gap = pair[1] - pair[0];
        for r in 1..=between {
            // r / (between + 1) of the way, as the same fraction of the gap each time.
            let at = pair[0] + gap * (r as f64 / (between + 1) as f64);
            if at > pair[0] && at < pair[1] {
                grid.push(at);
            }
        }
    }
    grid.push(u[d - 1]);
    grid
}

/// What the search needs to know of each position.
struct Spot {
    at: f64,
    /// Points with x ≤ `at`.
    upto: usize,
    /// Distinct x ≤ `at`, and < `at`.
    distinct_upto: usize,
    distinct_before: usize,
}

/// The positions of the grid, walked from the start or from the end.
struct Way<'a> {
    data: &'a Data,
    spots: Vec<Spot>,
    back: bool,
}

impl<'a> Way<'a> {
    fn new(data: &'a Data, grid: &[f64], back: bool) -> Self {
        let spots = grid
            .iter()
            .map(|&at| {
                let (distinct_upto, distinct_before) = data.distinct_upto(at);
                Spot {
                    at,
                    upto: data.upto(at),
                    distinct_upto,
                    distinct_before,
                }
            })
            .collect();
        Self { data, spots, back }
    }

    /// The position of step `q`.
    fn at(&self, q: usize) -> usize {
        if self.back {
            self.spots.len() - 1 - q
        } else {
            q
        }
    }

    /// The line from step `a` to step `b`, with `a < b`, if it has two distinct x at least.
    fn line(&self, a: usize, b: usize) -> Option<Line> {
        let (lo, hi) = if self.back {
            (self.at(b), self.at(a))
        } else {
            (a, b)
        };
        let (start, end) = (&self.spots[lo], &self.spots[hi]);
        if end.distinct_upto < start.distinct_before + 2 {
            return None;
        }
        let from = if lo == 0 { 0 } else { start.upto };
        let line = self.data.line(start.at, end.at, from, end.upto);
        Some(if self.back { backwards(&line) } else { line })
    }

    /// The distinct x at step `q` or further on.
    fn room(&self, q: usize) -> usize {
        let spot = &self.spots[self.at(q)];
        if self.back {
            spot.distinct_upto
        } else {
            self.data.distinct.len() - spot.distinct_before
        }
    }
}

/// `sets[j][q]`: the parabolas of the best errors of `j` lines from the first step to step
/// `q`, as functions of the height there, of the curves whose error is below `bound`.
fn sweep(way: &Way, segments: usize, bound: f64) -> Vec<Vec<Vec<Parabola>>> {
    let m = way.spots.len();
    let k = segments;
    // Above what rounding can move a sum of squares of about `yy`.
    let tolerance = 1e-10 * bound + 1e-12 * way.data.yy + 1e-300;
    let bound = bound + tolerance;
    let mut sets: Vec<Vec<Vec<Parabola>>> = vec![vec![Vec::new(); m]; k + 1];
    sets[0][0].push(Parabola {
        from: (u32::MAX, u32::MAX),
        ..NOTHING
    });
    let rest = rest(way, k);
    let mut found: Vec<Vec<Parabola>> = vec![Vec::new(); k + 1];
    for b in 1..m {
        for set in &mut found {
            set.clear();
        }
        // What j lines may cost up to here, when the rest costs `rest[k - j][b]` at least.
        let under: Vec<f64> = (0..=k).map(|j| bound - rest[k - j][b]).collect();
        // j lines that end here must leave room for the other k − j.
        let room = way.room(b);
        for a in (0..b).rev() {
            if (1..=k).all(|j| sets[j - 1][a].is_empty()) {
                continue;
            }
            let Some(line) = way.line(a, b) else {
                continue;
            };
            for j in 1..=k {
                if (j == k && b != m - 1) || (j < k && room < k - j + 1) {
                    continue;
                }
                for (i, p) in sets[j - 1][a].iter().enumerate() {
                    if let Some(next) = extend(p, &line, (a, i))
                        && next.least() <= under[j]
                    {
                        found[j].push(next);
                    }
                }
            }
        }
        for j in 1..=k {
            let mut set = std::mem::take(&mut found[j]);
            envelope::prune(&mut set, under[j], tolerance);
            sets[j][b] = set;
        }
    }
    sets
}

/// The steps of the curve whose last parabola is `sets[j][q][i]`, from the first.
fn trace(sets: &[Vec<Vec<Parabola>>], j: usize, q: usize, i: usize) -> Vec<usize> {
    let mut steps = vec![q];
    let mut at = sets[j][q][i];
    let mut j = j;
    while at.from.0 != u32::MAX {
        let (a, i) = (at.from.0 as usize, at.from.1 as usize);
        steps.push(a);
        j -= 1;
        at = sets[j][a][i];
    }
    steps.reverse();
    steps
}

/// The positions, by index into `grid`, of the best `segments` lines whose squared error is
/// below `bound`, if there are any. `grid[0]` and its last are the ends.
pub(crate) fn best(data: &Data, grid: &[f64], segments: usize, bound: f64) -> Option<Vec<usize>> {
    let sets = sweep(&Way::new(data, grid, false), segments, bound);
    let m = grid.len();
    let (i, _) = sets[segments][m - 1]
        .iter()
        .enumerate()
        .min_by(|(_, p), (_, q)| p.least().total_cmp(&q.least()))?;
    Some(trace(&sets, segments, m - 1, i))
}

/// A curve through one place: its error, the breakpoint there, its position, and the
/// parabolas ahead and behind.
type Found = (f64, usize, usize, usize, usize);

/// Curves to refine, from the grid: for each breakpoint and each place it can be, a distinct
/// x or a gap between two, the best curve on the grid with that breakpoint there, from a
/// sweep from each end. The best of these first, and none above `bound`.
fn starts(
    data: &Data,
    grid: &[f64],
    segments: usize,
    bound: f64,
    most: usize,
) -> Vec<(Vec<f64>, usize)> {
    let k = segments;
    let m = grid.len();
    let ahead = Way::new(data, grid, false);
    let behind = Way::new(data, grid, true);
    let (fore, back) = (sweep(&ahead, k, bound), sweep(&behind, k, bound));
    let places = 2 * data.distinct.len();
    let mut found: Vec<Found> = Vec::new();
    for j in 1..k {
        let mut by_place: Vec<Option<Found>> = vec![None; places];
        for p in 1..m - 1 {
            let spot = &ahead.spots[p];
            // 2i at the i-th distinct x, 2i − 1 in the gap before it.
            let place = if spot.distinct_upto > spot.distinct_before {
                2 * spot.distinct_before
            } else {
                2 * spot.distinct_before - 1
            };
            for (f, one) in fore[j][p].iter().enumerate() {
                for (b, other) in back[k - j][m - 1 - p].iter().enumerate() {
                    let error = one.plus(other).least();
                    if error <= bound && by_place[place].is_none_or(|(e, ..)| error < e) {
                        by_place[place] = Some((error, j, p, f, b));
                    }
                }
            }
        }
        found.extend(by_place.into_iter().flatten());
    }
    found.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut curves: Vec<(Vec<f64>, usize)> = Vec::new();
    for (_, j, p, f, b) in found {
        let mut steps = trace(&fore, j, p, f);
        let behind_steps = trace(&back, k - j, m - 1 - p, b);
        steps.extend(behind_steps.iter().rev().skip(1).map(|&q| m - 1 - q));
        let curve: Vec<f64> = steps.iter().map(|&s| grid[s]).collect();
        if curve.len() == k + 1 && !curves.iter().any(|(c, i)| *i == j && *c == curve) {
            curves.push((curve, j));
            if curves.len() == most {
                break;
            }
        }
    }
    curves
}

/// `rest[r][q]`: a lower bound on the error of `r` lines from step `q` to the last. It is the
/// least error of `r` lines that need not meet, each fitted on its own to the points between
/// two steps; rounding is taken off so that it never says more than it knows.
fn rest(way: &Way, k: usize) -> Vec<Vec<f64>> {
    let m = way.spots.len();
    let mut rest = vec![vec![f64::INFINITY; m]; k + 1];
    rest[0][m - 1] = 0.0;
    for b in (0..m - 1).rev() {
        for c in b + 1..m {
            let alone = way.line(b, c).map_or(0.0, |line| free(&line));
            for r in 1..=k {
                rest[r][b] = rest[r][b].min(alone + rest[r - 1][c]);
            }
        }
    }
    let slack = 1e-12 * way.data.yy;
    for row in &mut rest {
        for v in row.iter_mut() {
            *v = (*v - slack).max(0.0);
        }
    }
    rest
}

/// The least error of a line through the points of `line`, wherever it starts and ends:
/// least squares on its own, or zero when its points do not fix a line.
fn free(line: &Line) -> f64 {
    if line.det <= 0.0 {
        return 0.0;
    }
    let fit = (line.c * line.d * line.d - 2.0 * line.b * line.d * line.e
        + line.a * line.e * line.e)
        / line.det;
    (line.f - fit).max(0.0)
}

/// The best error up to the end of `line`, as a function of the height there, from the best
/// error up to its start, `p`, as a function of the height there: the least, over the
/// height at the start, of their sum.
fn extend(p: &Parabola, line: &Line, from: (usize, usize)) -> Option<Parabola> {
    // p(u) + A u² + 2B uv + C v² − 2D u − 2E v + F, least over u.
    let s = p.a + line.a;
    if s <= 0.0 || !s.is_finite() {
        return None;
    }
    let g = p.b + line.d;
    let next = Parabola {
        // C − B²/s, without the difference: (C p.a + AC − B²) / s.
        a: line.c.mul_add(p.a, line.det) / s,
        b: line.e - g * line.b / s,
        c: line.f + p.c - g * g / s,
        from: (u32::try_from(from.0).ok()?, u32::try_from(from.1).ok()?),
    };
    next.c.is_finite().then_some(next)
}

/// The first line with fewer than two distinct x, from `breaks[j]` to `breaks[j + 1]`, the
/// first and the last taking in the points beyond the ends.
pub(crate) fn short(data: &Data, breaks: &[f64]) -> Option<usize> {
    let k = breaks.len() - 1;
    (0..k).find(|&j| {
        let lo = if j == 0 { f64::NEG_INFINITY } else { breaks[j] };
        let hi = if j + 1 == k {
            f64::INFINITY
        } else {
            breaks[j + 1]
        };
        data.distinct_upto(hi).0 < data.distinct_upto(lo).1 + 2
    })
}

/// Whether the breakpoints increase and each line has two distinct x at least.
fn valid(data: &Data, breaks: &[f64]) -> bool {
    breaks.windows(2).all(|pair| pair[0] < pair[1]) && short(data, breaks).is_none()
}

/// Breakpoints spread evenly over the distinct x on the grid: lines that are valid.
pub(crate) fn even(data: &Data, grid: &[f64], segments: usize) -> Option<Vec<f64>> {
    let on: Vec<f64> = grid
        .iter()
        .copied()
        .filter(|v| data.distinct.binary_search_by(|u| u.total_cmp(v)).is_ok())
        .collect();
    if on.len() <= segments {
        return None;
    }
    let breaks: Vec<f64> = (0..=segments)
        .map(|i| on[i * (on.len() - 1) / segments])
        .collect();
    valid(data, &breaks).then_some(breaks)
}

/// No error yet, whatever the height.
const NOTHING: Parabola = Parabola {
    a: 0.0,
    b: 0.0,
    c: 0.0,
    from: (0, 0),
};

/// The same line seen from its end: for errors that run from the right.
fn backwards(line: &Line) -> Line {
    Line {
        a: line.c,
        b: line.b,
        c: line.a,
        d: line.e,
        e: line.d,
        ..*line
    }
}

/// The best error of `lines`, one after another, as a function of the height at the end
/// of the last.
fn chain(lines: impl IntoIterator<Item = Line>) -> Option<Parabola> {
    lines
        .into_iter()
        .try_fold(NOTHING, |p, line| extend(&p, &line, (0, 0)))
}

/// The height where `p` is least, and its least.
fn lowest(p: &Parabola) -> Option<(f64, f64)> {
    (p.a > 0.0).then(|| (p.b / p.a, p.least()))
}

/// The height at the start of `line` that is best after `p`, given the height `v` at its end.
fn before(p: &Parabola, line: &Line, v: f64) -> f64 {
    (p.b + line.d - line.b * v) / (p.a + line.a)
}

/// The curve as its breakpoints, and what one breakpoint can best be moved to.
struct Moves<'a> {
    data: &'a Data,
    breaks: Vec<f64>,
}

impl Moves<'_> {
    /// The points of the line from breakpoint `j`, where the first line starts with the
    /// first point.
    fn from(&self, j: usize) -> usize {
        if j == 0 {
            0
        } else {
            self.data.upto(self.breaks[j])
        }
    }

    /// The points up to breakpoint `j`, where the last line ends with the last point.
    fn to(&self, j: usize) -> usize {
        if j + 1 == self.breaks.len() {
            self.data.len()
        } else {
            self.data.upto(self.breaks[j])
        }
    }

    fn line(&self, j: usize) -> Line {
        let (start, end) = (self.breaks[j], self.breaks[j + 1]);
        self.data.line(start, end, self.from(j), self.to(j + 1))
    }

    /// The best place for breakpoint `j` between the breakpoints at its sides, the others
    /// where they are, and the error there. It is exact (Hudson, "Fitting segmented curves
    /// whose join points have to be estimated", JASA 61, 1966): at a distinct x the lines
    /// meet there; inside a gap between two distinct x, the two lines at its sides are the
    /// best ones that need not meet, and the breakpoint is where they cross, if they cross
    /// inside the gap. Anywhere else in the gap is worse than one of these.
    #[allow(clippy::many_single_char_names)]
    fn best(&self, j: usize) -> Option<(f64, f64)> {
        let k = self.breaks.len() - 1;
        let (lo, hi) = (self.breaks[j - 1], self.breaks[j + 1]);
        let left = chain((0..j - 1).map(|i| self.line(i)))?;
        let right = chain((j + 1..k).rev().map(|i| backwards(&self.line(i))))?;
        let (from, to) = (self.from(j - 1), self.to(j + 1));
        let u = &self.data.distinct;
        let ends = &self.data.ends;
        let first = u.partition_point(|&v| v <= lo);
        let last = u.partition_point(|&v| v < hi);
        // Distinct x from lo up to u[i] are i + 1 − below; from u[i] up to hi, upto − i.
        let below = u.partition_point(|&v| v < lo);
        let upto = u.partition_point(|&v| v <= hi);
        let mut found: Option<(f64, f64)> = None;
        let mut keep = |at: f64, error: f64| {
            if error.is_finite() && found.is_none_or(|(_, e)| error < e) {
                found = Some((at, error));
            }
        };
        // At each distinct x inside.
        for i in first..last {
            if i + 1 < below + 2 || upto < i + 2 {
                continue;
            }
            let (at, mid) = (u[i], ends[i]);
            let to_here = self.data.line(lo, at, from, mid);
            let on = self.data.line(at, hi, mid, to);
            if let Some(p) = extend(&left, &to_here, (0, 0)).and_then(|p| extend(&p, &on, (0, 0))) {
                keep(at, p.plus(&right).least());
            }
        }
        // Inside each gap whose ends are both in reach.
        for i in first.saturating_sub(1)..last {
            let (a, b) = (u[i], u[i + 1]);
            if a < lo || b > hi || i + 1 < below + 2 || upto < i + 3 {
                continue;
            }
            let mid = a / 2.0 + b / 2.0;
            let cut = ends[i];
            let to_gap = self.data.line(lo, mid, from, cut);
            let from_gap = self.data.line(mid, hi, cut, to);
            let Some(p) = extend(&left, &to_gap, (0, 0)) else {
                continue;
            };
            let Some(q) = extend(&right, &backwards(&from_gap), (0, 0)) else {
                continue;
            };
            let (Some((end, e1)), Some((start, e2))) = (lowest(&p), lowest(&q)) else {
                continue;
            };
            // The two lines, by their heights at their ends.
            let back = before(&left, &to_gap, end);
            let ahead = before(&right, &backwards(&from_gap), start);
            let s1 = (end - back) / (mid - lo);
            let s2 = (ahead - start) / (hi - mid);
            let cross = mid + (start - end) / (s1 - s2);
            if cross > a && cross < b {
                keep(cross, e1 + e2);
            }
        }
        found
    }

    /// The best curve with each breakpoint that is inside a gap between distinct x free to
    /// move in it, the others where they are, if the lines cross inside their gaps; and its
    /// error. Exact, as [`best`](Self::best), for all those breakpoints at once: the lines
    /// between two such breakpoints are fitted as a chain of their own.
    // A breakpoint at a value of x is that very number.
    #[allow(clippy::float_cmp)]
    fn settle(&self, frozen: Option<usize>) -> Option<(Vec<f64>, f64)> {
        let k = self.breaks.len() - 1;
        let u = &self.data.distinct;
        // Breakpoint j is free when it lies strictly inside a gap: (gap start, gap end).
        let gap = |j: usize| -> Option<(f64, f64)> {
            let at = self.breaks[j];
            let i = u.partition_point(|&v| v < at);
            (i > 0 && i < u.len() && u[i] != at).then(|| (u[i - 1], u[i]))
        };
        let free: Vec<usize> = (1..k)
            .filter(|&j| Some(j) != frozen && gap(j).is_some())
            .collect();
        if free.is_empty() {
            return None;
        }
        // The breakpoints to fit with, each free one at the middle of its gap, and the lines
        // with their points: up to the gap's start, from its end.
        let mut at = self.breaks.clone();
        for &j in &free {
            let (a, b) = gap(j)?;
            at[j] = a / 2.0 + b / 2.0;
        }
        let lines: Vec<Line> = (0..k)
            .map(|i| {
                self.data
                    .line(at[i], at[i + 1], self.from(i), self.to(i + 1))
            })
            .collect();
        let mut error = 0.0;
        // Per chain, the heights at its breakpoints, from its start to its stop.
        let mut heights: Vec<Vec<f64>> = Vec::new();
        let mut start = 0;
        for stop in free.iter().copied().chain([k]) {
            let mut parabolas = vec![NOTHING];
            for line in &lines[start..stop] {
                let next = extend(parabolas.last()?, line, (0, 0))?;
                parabolas.push(next);
            }
            let (mut h, least) = lowest(parabolas.last()?)?;
            error += least;
            let mut chain = vec![h];
            for i in (start..stop).rev() {
                h = before(&parabolas[i - start], &lines[i], h);
                chain.push(h);
            }
            chain.reverse();
            heights.push(chain);
            start = stop;
        }
        let mut moved = self.breaks.clone();
        for (n, &j) in free.iter().enumerate() {
            let (a, b) = gap(j)?;
            // The line before ends at at[j], the line after starts there.
            let (left, right) = (&heights[n], &heights[n + 1]);
            let (back, end) = (left[left.len() - 2], left[left.len() - 1]);
            let (start, ahead) = (right[0], right[1]);
            let s1 = (end - back) / (at[j] - at[j - 1]);
            let s2 = (ahead - start) / (at[j + 1] - at[j]);
            let cross = at[j] + (start - end) / (s1 - s2);
            if !(cross > a && cross < b) {
                return None;
            }
            moved[j] = cross;
        }
        Some((moved, error))
    }

    /// The error now, by the same sums as [`best`](Self::best).
    fn error(&self) -> Option<f64> {
        let k = self.breaks.len() - 1;
        chain((0..k).map(|i| self.line(i))).map(|p| p.least())
    }
}

/// Moves each breakpoint but `frozen`, one at a time, to its best place between the
/// breakpoints at its sides, then those inside gaps all at once, while that lowers the
/// error, for `rounds` rounds at most. The breakpoints, and their error by the sums.
pub(crate) fn refine(
    data: &Data,
    start: Vec<f64>,
    rounds: usize,
    frozen: Option<usize>,
) -> (Vec<f64>, f64) {
    let k = start.len() - 1;
    let mut moves = Moves {
        data,
        breaks: start,
    };
    let Some(mut now) = moves.error() else {
        return (moves.breaks, f64::INFINITY);
    };
    let small = 1e-13 * (now + data.yy);
    for _ in 0..rounds {
        let mut changed = false;
        for j in (1..k).filter(|&j| Some(j) != frozen) {
            if let Some((at, error)) = moves.best(j)
                && error < now - small
            {
                moves.breaks[j] = at;
                now = moves.error().unwrap_or(error);
                changed = true;
            }
        }
        // The breakpoints inside gaps, all at once.
        if let Some((breaks, error)) = moves.settle(frozen)
            && error < now - small
        {
            moves.breaks = breaks;
            now = moves.error().unwrap_or(error);
            changed = true;
        }
        if !changed {
            break;
        }
    }
    (moves.breaks, now)
}

/// The breakpoints of the best curve of `segments` lines on the grid of `between` positions
/// in each gap and `max` in all, then refined if `refine_them`.
pub(crate) fn search(
    data: &Data,
    between: usize,
    max: usize,
    segments: usize,
    refine_them: bool,
) -> Option<Vec<f64>> {
    let grid = grid(data, between, max);
    // First bounds: breakpoints spread evenly, then the best on a few positions of the grid.
    let even = even(data, &grid, segments)?;
    if segments == 1 {
        return Some(even);
    }
    let (_, mut bound) = solve::heights(data, &even)?;
    let mut chosen = even;
    let better = |breaks: Vec<f64>, bound: &mut f64, chosen: &mut Vec<f64>| {
        if valid(data, &breaks)
            && let Some((_, ssr)) = solve::heights(data, &breaks)
            && ssr < *bound
        {
            *bound = ssr;
            *chosen = breaks;
        }
    };
    if grid.len() > 64 {
        let small: Vec<f64> = (0..64).map(|i| grid[i * (grid.len() - 1) / 63]).collect();
        if let Some(path) = best(data, &small, segments, bound) {
            better(
                path.iter().map(|&p| small[p]).collect(),
                &mut bound,
                &mut chosen,
            );
        }
    }
    // With refining: that one refined, for a near bound; then curves from a sparser grid,
    // each refined, for curves the grid alone would miss. The best of them all is a bound
    // that saves time on the full grid.
    if refine_them && segments > 1 {
        let wide = bound;
        better(
            refine(data, chosen.clone(), 100, None).0,
            &mut bound,
            &mut chosen,
        );
        let sparse = self::grid(data, between.min(5), max.min(150));
        // Each one costs a pass over the points: fewer of them when there are many.
        let most = (128_000 / data.distinct.len()).clamp(4, 64);
        let mut tried: Vec<(Vec<f64>, f64)> = starts(data, &sparse, segments, wide * 1.25, most)
            .into_iter()
            .map(|(start, j)| refine(data, start, 2, Some(j)))
            .collect();
        tried.sort_by(|a, b| a.1.total_cmp(&b.1));
        for (start, _) in tried.into_iter().take(4) {
            better(refine(data, start, 100, None).0, &mut bound, &mut chosen);
        }
    }
    if let Some(path) = best(data, &grid, segments, bound) {
        let on_grid: Vec<f64> = path.iter().map(|&p| grid[p]).collect();
        if let Some((_, ssr)) = solve::heights(data, &on_grid)
            && ssr <= bound
        {
            bound = ssr;
            chosen = on_grid;
        }
    }
    if refine_them && segments > 1 {
        better(
            refine(data, chosen.clone(), 100, None).0,
            &mut bound,
            &mut chosen,
        );
    }
    Some(chosen)
}

#[cfg(test)]
mod tests {
    use super::{Moves, refine};
    use crate::data::Data;
    use crate::solve;

    /// Three points at each of 0, 1, …, 9, on `curve`, a little apart.
    fn repeated(curve: fn(f64) -> f64) -> Data {
        let x: Vec<f64> = (0..30).map(|i| f64::from(i / 3)).collect();
        let y: Vec<f64> = (0..30)
            .map(|i| curve(f64::from(i / 3)) + 0.05 * f64::from(i % 3))
            .collect();
        Data::new(&x, &y).unwrap()
    }

    /// Corners inside gaps.
    fn corners(v: f64) -> f64 {
        (v - 2.4).abs() - 1.6 * (v - 6.7).max(0.0)
    }

    /// A rise from 1.5 to 2: a line over 2 alone would fit it, but is not allowed.
    fn ramp(v: f64) -> f64 {
        (2.0 * (v - 1.5)).clamp(0.0, 1.0)
    }

    /// The true error of `breaks`, by least squares.
    fn error(data: &Data, breaks: &[f64]) -> f64 {
        solve::heights(data, breaks).map_or(f64::INFINITY, |(_, ssr)| ssr)
    }

    #[test]
    fn a_move_is_to_the_best_place_and_says_its_error() {
        for curve in [corners, ramp] {
            moves_are_exact(&repeated(curve));
        }
    }

    fn moves_are_exact(data: &Data) {
        let u = data.distinct.clone();
        // At values of x, and inside gaps.
        let gap = |i: usize| u[i] / 2.0 + u[i + 1] / 2.0;
        for start in [
            [u[0], u[3], u[6], u[9]],
            [u[0], u[1], u[5], u[9]],
            [u[0], gap(1), u[6], u[9]],
            [u[0], gap(2), u[6], u[9]],
            [u[0], u[4], gap(7), u[9]],
        ] {
            for j in 1..3 {
                let moves = Moves {
                    data,
                    breaks: start.to_vec(),
                };
                let (at, claimed) = moves.best(j).unwrap();
                let mut placed = start.to_vec();
                placed[j] = at;
                let real = error(data, &placed);
                assert!(super::valid(data, &placed), "{start:?} {j}: {placed:?}");
                assert!(
                    (claimed - real).abs() <= 1e-12 * (1.0 + real),
                    "{start:?} {j}: {claimed} against {real}"
                );
                // No place between the neighbours is better.
                let (lo, hi) = (start[j - 1], start[j + 1]);
                for i in 1..2000 {
                    let mut tried = start.to_vec();
                    tried[j] = lo + (hi - lo) * f64::from(i) / 2000.0;
                    if super::valid(data, &tried) {
                        assert!(
                            error(data, &tried) >= real - 1e-12 * (1.0 + real),
                            "{start:?} {j} at {}",
                            tried[j]
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn settling_says_its_error() {
        let data = repeated(corners);
        let u = data.distinct.clone();
        // Breakpoints inside gaps, near where the corners are.
        let start = vec![
            u[0],
            f64::midpoint(u[2], u[3]),
            f64::midpoint(u[6], u[7]),
            u[9],
        ];
        let moves = Moves {
            data: &data,
            breaks: start.clone(),
        };
        let (breaks, claimed) = moves.settle(None).unwrap();
        let real = error(&data, &breaks);
        assert!(
            (claimed - real).abs() <= 1e-12 * (1.0 + real),
            "{claimed} against {real}"
        );
        assert!(real <= error(&data, &start));
        // Refining from there finds no better place for either.
        let (refined, now) = refine(&data, breaks.clone(), 100, None);
        assert!(
            (now - real).abs() <= 1e-12 * (1.0 + real),
            "{refined:?} {now} against {breaks:?} {real}"
        );
    }
}
