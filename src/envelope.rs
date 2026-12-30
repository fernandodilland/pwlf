//! The best error so far at a breakpoint, as a function of the height of the curve there:
//! the minimum of a set of parabolas. A parabola that is never the minimum can be dropped,
//! as what follows depends on the height only (Maidstone, Fearnhead and Letchford,
//! "Detecting changes in slope with an L0 penalty", J. Computational and Graphical
//! Statistics 28(2), 2019, §3).

/// `a v² − 2 b v + c`, with `a ≥ 0`, and the path that led to it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Parabola {
    pub(crate) a: f64,
    pub(crate) b: f64,
    pub(crate) c: f64,
    /// The position of the previous breakpoint, and the parabola there.
    pub(crate) from: (u32, u32),
}

impl Parabola {
    pub(crate) fn at(&self, v: f64) -> f64 {
        (self.a * v - 2.0 * self.b).mul_add(v, self.c)
    }

    fn slope(&self, v: f64) -> f64 {
        2.0 * (self.a * v - self.b)
    }

    /// The sum of the two, as functions of the same height.
    pub(crate) fn plus(&self, other: &Self) -> Self {
        let (a, b, c) = (self.a + other.a, self.b + other.b, self.c + other.c);
        Self { a, b, c, ..*self }
    }

    /// Its least value.
    pub(crate) fn least(&self) -> f64 {
        if self.a > 0.0 {
            self.c - self.b * self.b / self.a
        } else {
            self.c
        }
    }

    /// The heights where it is at most `bound`, if it ever is and is not flat.
    fn below(&self, bound: f64) -> Option<(f64, f64)> {
        let half = (self.b * self.b - self.a * (self.c - bound))
            .max(0.0)
            .sqrt();
        let (lo, hi) = ((self.b - half) / self.a, (self.b + half) / self.a);
        (self.a > 0.0 && self.least() <= bound).then_some((lo, hi))
    }
}

/// The first height `v ≥ from` where `other` is lower than `cur`, if any.
fn first_below(cur: &Parabola, other: &Parabola, from: f64) -> f64 {
    // other − cur = da v² − 2 db v + dc
    let (da, db, dc) = (other.a - cur.a, other.b - cur.b, other.c - cur.c);
    if da == 0.0 {
        if db == 0.0 {
            return if dc < 0.0 { from } else { f64::INFINITY };
        }
        let root = dc / (2.0 * db);
        return if db > 0.0 {
            root.max(from)
        } else if root > from {
            from
        } else {
            f64::INFINITY
        };
    }
    let disc = db * db - da * dc;
    if disc <= 0.0 {
        // No crossing: other is above everywhere if da > 0, below everywhere if not.
        return if da > 0.0 { f64::INFINITY } else { from };
    }
    // The roots, without cancellation.
    let q = db + disc.sqrt().copysign(db);
    let (r1, r2) = if q == 0.0 {
        (0.0, 0.0)
    } else {
        let (s, t) = (q / da, dc / q);
        (s.min(t), s.max(t))
    };
    if da > 0.0 {
        // Below between the roots.
        if r2 <= from {
            f64::INFINITY
        } else {
            r1.max(from)
        }
    } else if from < r1 {
        // Below outside them.
        from
    } else {
        r2.max(from)
    }
}

/// Drops the parabolas that are above `bound` everywhere, and those that are never the
/// lowest where some parabola is below `bound`. When in doubt, a parabola is kept: keeping
/// one too many costs time, never the result.
pub(crate) fn prune(set: &mut Vec<Parabola>, bound: f64, tolerance: f64) {
    set.retain(|p| p.least() <= bound);
    // A flat one is the same whatever the height, and what can follow it is the same for
    // all: the lowest of them is enough. It is kept, last, as where no curved one is below
    // `bound` it is the lowest.
    let flat = set
        .iter()
        .filter(|p| p.a <= 0.0)
        .min_by(|p, q| p.c.total_cmp(&q.c))
        .copied();
    if let Some(flat) = flat {
        set.retain(|p| p.a > 0.0);
        set.push(flat);
    }
    if set.len() < 2 {
        return;
    }
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for p in set.iter() {
        if let Some((l, h)) = p.below(bound) {
            lo = lo.min(l);
            hi = hi.max(h);
        }
    }
    if !(lo.is_finite() && hi.is_finite() && lo < hi) {
        return;
    }
    let mut keep = lowest(set, lo, hi, tolerance);
    if flat.is_some() {
        keep[set.len() - 1] = true;
    }
    let mut i = 0;
    set.retain(|_| {
        i += 1;
        keep[i - 1]
    });
}

/// Which parabolas are the lowest somewhere in `[lo, hi]`, near enough: a sweep from `lo`
/// that follows one of the lowest and moves on when another goes more than twice
/// `tolerance` below it. The lowest of those kept is then never more than twice `tolerance`
/// above the lowest of all, and every move is to a point further on. Of those that tie,
/// one is enough: with points on a few lines and more lines asked for, thousands tie.
fn lowest(set: &[Parabola], lo: f64, hi: f64, tolerance: f64) -> Vec<bool> {
    let n = set.len();
    let mut keep = vec![false; n];
    let step = (hi - lo) * 1e-12;
    // Of those within `tolerance` of the lowest at `v`, the one that goes lowest just after
    // `v` is followed, and kept.
    let settle = |v: f64, keep: &mut [bool]| -> usize {
        let least = set.iter().map(|p| p.at(v)).fold(f64::INFINITY, f64::min);
        let mut next = None;
        for (i, p) in set.iter().enumerate() {
            let key = (p.slope(v), p.a);
            if p.at(v) <= least + tolerance && next.is_none_or(|(_, k): (usize, _)| key < k) {
                next = Some((i, key));
            }
        }
        let i = next.map_or(0, |(i, _)| i);
        keep[i] = true;
        i
    };
    let mut cur = settle(lo, &mut keep);
    let mut at = lo;
    for _ in 0..8 * n + 64 {
        let next = (0..n)
            .filter(|&j| j != cur)
            .map(|j| {
                let raised = Parabola {
                    c: set[j].c + 2.0 * tolerance,
                    ..set[j]
                };
                first_below(&set[cur], &raised, at)
            })
            .fold(f64::INFINITY, f64::min);
        if next > hi {
            return keep;
        }
        let v = next.max(at + step);
        cur = settle(v, &mut keep);
        at = v;
    }
    // No end to the crossings: keep them all.
    vec![true; n]
}

#[cfg(test)]
mod tests {
    use super::{Parabola, prune};
    use proptest::prelude::*;

    fn parabola(a: f64, b: f64, c: f64) -> Parabola {
        Parabola {
            a,
            b,
            c,
            from: (0, 0),
        }
    }

    /// The lowest parabola at many heights: at every crossing, and between them.
    fn sampled(set: &[Parabola], lo: f64, hi: f64) -> Vec<f64> {
        let mut points = vec![lo, hi];
        for (i, p) in set.iter().enumerate() {
            for q in &set[i + 1..] {
                let (da, db, dc) = (p.a - q.a, p.b - q.b, p.c - q.c);
                let disc = db * db - da * dc;
                if da != 0.0 && disc >= 0.0 {
                    points.push((db - disc.sqrt()) / da);
                    points.push((db + disc.sqrt()) / da);
                } else if da == 0.0 && db != 0.0 {
                    points.push(dc / (2.0 * db));
                }
            }
        }
        points.retain(|v| (lo..=hi).contains(v));
        points.sort_by(f64::total_cmp);
        let mut all = points.clone();
        for pair in points.windows(2) {
            all.push(pair[0] / 2.0 + pair[1] / 2.0);
        }
        for i in 0..=200 {
            all.push(lo + (hi - lo) * f64::from(i) / 200.0);
        }
        all
    }

    fn check(set: &[Parabola], bound: f64) {
        let mut kept = set.to_vec();
        prune(&mut kept, bound, 1e-9);
        let (lo, hi) = set
            .iter()
            .filter(|p| p.least() <= bound)
            .map(|p| {
                let half = (p.b * p.b - p.a * (p.c - bound)).max(0.0).sqrt();
                ((p.b - half) / p.a, (p.b + half) / p.a)
            })
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), (a, b)| {
                (l.min(a), h.max(b))
            });
        if !lo.is_finite() {
            assert_eq!(kept, Vec::new());
            return;
        }
        for v in sampled(set, lo, hi) {
            let all = set.iter().map(|p| p.at(v)).fold(f64::INFINITY, f64::min);
            let left = kept.iter().map(|p| p.at(v)).fold(f64::INFINITY, f64::min);
            if all <= bound {
                assert!(
                    left <= all + 1e-8 * (1.0 + all.abs()),
                    "at {v}: {left} > {all}"
                );
            }
        }
    }

    #[test]
    fn keeps_each_parabola_that_is_lowest_somewhere() {
        // Three that take turns, one that never wins, one above the bound.
        let set = vec![
            parabola(1.0, -2.0, 4.0),
            parabola(1.0, 2.0, 4.0),
            parabola(4.0, 0.0, 0.5),
            parabola(1.0, 0.0, 3.0),
            parabola(1.0, 0.0, 50.0),
        ];
        let mut kept = set.clone();
        prune(&mut kept, 10.0, 1e-9);
        assert_eq!(kept, [set[0], set[1], set[2]]);
        check(&set, 10.0);
    }

    #[test]
    fn of_flat_ones_the_lowest_is_enough() {
        // The same whatever the height: what follows is the same for all.
        // The one at 1 not quite flat, as rounding leaves them.
        let flat = [
            parabola(0.0, 0.0, 3.0),
            parabola(0.0, 1e-18, 1.0),
            parabola(0.0, 0.0, 2.0),
        ];
        let mut kept = flat.to_vec();
        prune(&mut kept, 10.0, 1e-9);
        assert_eq!(kept, [flat[1]]);
        // Among curved ones: v² is lowest near 0, the flat one at 1 further out, and the
        // last is never lowest.
        let mut set = flat.to_vec();
        set.extend([parabola(1.0, 0.0, 0.0), parabola(1.0, 5.0, 30.0)]);
        let mut kept = set.clone();
        prune(&mut kept, 10.0, 1e-9);
        assert_eq!(kept, [set[3], flat[1]]);
        // Nowhere lower than v² by more than the tolerance where v² is below the bound,
        // but the only one below it further out.
        let edge = parabola(0.0, 0.0, 10.0 - 1e-10);
        let mut kept = vec![parabola(1.0, 0.0, 0.0), edge];
        prune(&mut kept, 10.0, 1e-9);
        assert!(kept.contains(&edge));
    }

    #[test]
    fn ties_and_copies_are_kept_or_dropped_safely() {
        let p = parabola(2.0, 1.0, 1.0);
        check(&[p, p, p], 5.0);
        // Touching at one height.
        check(&[parabola(1.0, 0.0, 0.0), parabola(2.0, 0.0, 0.0)], 1.0);
        // Nearly the same.
        check(
            &[parabola(1.0, 0.5, 1.0), parabola(1.0 + 1e-15, 0.5, 1.0)],
            2.0,
        );
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(2_000))]

        #[test]
        fn the_lowest_of_the_kept_is_the_lowest_of_all(
            set in prop::collection::vec(
                (1e-6f64..10.0, -10.0f64..10.0, -5.0f64..5.0)
                    .prop_map(|(a, b, c)| parabola(a, b * a, c + b * b * a)),
                1..40,
            ),
            bound in 0.0f64..20.0,
        ) {
            check(&set, bound);
        }

        #[test]
        fn crowds_of_parabolas_close_together(
            base in (0.5f64..2.0, -1.0f64..1.0, 0.0f64..1.0),
            jitter in prop::collection::vec((-1e-9f64..1e-9, -1e-9f64..1e-9, -1e-9f64..1e-9), 2..30),
        ) {
            let set: Vec<Parabola> = jitter
                .iter()
                .map(|&(a, b, c)| parabola(base.0 + a, base.1 + b, base.2 + base.1 * base.1 / base.0 + c))
                .collect();
            check(&set, 2.0);
        }
    }
}
