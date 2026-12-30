//! Inputs at the edges: each error with its kind, and data out of order, repeated,
//! straight, flat, or far from zero.

// Lengths and counts of small test data, far below 2^53.
#![allow(clippy::cast_precision_loss)]

use pwlf::{Error, Search};

fn line_fit(x: &[f64], y: &[f64]) -> (f64, f64) {
    let n = x.len() as f64;
    let (mx, my) = (x.iter().sum::<f64>() / n, y.iter().sum::<f64>() / n);
    let sxy: f64 = x.iter().zip(y).map(|(a, b)| (a - mx) * (b - my)).sum();
    let sxx: f64 = x.iter().map(|a| (a - mx) * (a - mx)).sum();
    let slope = sxy / sxx;
    (my - slope * mx, slope)
}

#[test]
fn each_error_says_what_is_wrong() {
    let x = [0.0, 1.0, 2.0, 3.0];
    let y = [0.0, 1.0, 0.0, 1.0];
    assert_eq!(
        pwlf::fit(&x, &y[..3], 1).unwrap_err(),
        Error::Length { x: 4, y: 3 }
    );
    assert_eq!(
        pwlf::fit(&[0.0, 1.0, f64::NAN], &[0.0; 3], 1).unwrap_err(),
        Error::NotFinite { index: 2 }
    );
    assert_eq!(
        pwlf::fit(&x, &[0.0, f64::INFINITY, 0.0, 0.0], 1).unwrap_err(),
        Error::NotFinite { index: 1 }
    );
    assert_eq!(pwlf::fit(&x, &y, 0).unwrap_err(), Error::NoSegments);
    let many = pwlf::fit(&x, &y, usize::MAX).unwrap_err();
    assert_eq!(
        many,
        Error::TooFewPoints {
            distinct: 4,
            segments: usize::MAX
        }
    );
    assert!(
        many.to_string().contains(&format!("{} lines", usize::MAX)),
        "{many}"
    );
    assert_eq!(
        pwlf::fit(&x, &y, 4).unwrap_err(),
        Error::TooFewPoints {
            distinct: 4,
            segments: 4
        }
    );
    assert_eq!(
        pwlf::fit(&[], &[], 1).unwrap_err(),
        Error::TooFewPoints {
            distinct: 0,
            segments: 1
        }
    );
    assert_eq!(
        pwlf::fit(&[2.0; 5], &[1.0; 5], 1).unwrap_err(),
        Error::TooFewPoints {
            distinct: 1,
            segments: 1
        }
    );
    assert_eq!(
        Search::new().choose(&x, &y, 0).unwrap_err(),
        Error::NoSegments
    );
    for breaks in [
        &[1.0][..],
        &[0.0, 2.0, 1.0],
        &[0.0, 0.0, 3.0],
        &[0.0, f64::NAN, 3.0],
    ] {
        assert_eq!(
            pwlf::fit_with_breaks(&x, &y, breaks).unwrap_err(),
            Error::Breaks,
            "{breaks:?}"
        );
    }
    // From 1.5 to 2.5 there is one value of x.
    assert_eq!(
        pwlf::fit_with_breaks(&x, &y, &[0.0, 1.5, 2.5, 3.0]).unwrap_err(),
        Error::EmptySegment { segment: 1 }
    );
    // Two breakpoints so close that, against the spread of x, they are the same number.
    let far: Vec<f64> = (0..=10).map(|i| f64::from(i) * 1e6).collect();
    let line: Vec<f64> = (0..=10).map(f64::from).collect();
    assert_eq!(
        pwlf::fit_with_breaks(&far, &line, &[3.0, 3.0f64.next_up()]).unwrap_err(),
        Error::EmptySegment { segment: 0 }
    );
    assert_eq!(
        pwlf::fit_with_breaks(&far, &line, &[0.0, 3.0, 3.0f64.next_up()]).unwrap_err(),
        Error::EmptySegment { segment: 1 }
    );
    for error in [
        Error::Length { x: 1, y: 2 },
        Error::Breaks,
        Error::EmptySegment { segment: 3 },
    ] {
        assert_ne!(error.to_string(), "");
    }
}

#[test]
fn the_order_of_the_points_does_not_matter() {
    let x: Vec<f64> = (0..40).map(|i| f64::from(i) * 0.25).collect();
    let y: Vec<f64> = x
        .iter()
        .map(|&v| (v - 3.1).abs() + 0.3 * (v * 7.0).sin())
        .collect();
    // The same points, shuffled by a fixed permutation.
    let order: Vec<usize> = (0..40).map(|i| (i * 17 + 5) % 40).collect();
    let (xs, ys): (Vec<f64>, Vec<f64>) = order.iter().map(|&i| (x[i], y[i])).unzip();
    let (a, b) = (
        pwlf::fit(&x, &y, 3).unwrap(),
        pwlf::fit(&xs, &ys, 3).unwrap(),
    );
    assert!((a.ssr() - b.ssr()).abs() <= 1e-12 * a.ssr());
    for (p, q) in a.breaks().iter().zip(b.breaks()) {
        assert!(
            (p - q).abs() <= 1e-9,
            "{:?} against {:?}",
            a.breaks(),
            b.breaks()
        );
    }
}

#[test]
fn points_on_lines_have_no_error() {
    let x: Vec<f64> = (0..30).map(f64::from).collect();
    let straight: Vec<f64> = x.iter().map(|&v| 3.0 * v - 2.0).collect();
    for k in 1..=4 {
        let curve = pwlf::fit(&x, &straight, k).unwrap();
        assert!(curve.ssr() <= 1e-18, "{k} lines: {}", curve.ssr());
        assert!((curve.predict(12.5) - 35.5).abs() <= 1e-9);
    }
    let flat = vec![7.0; 30];
    let curve = pwlf::fit(&x, &flat, 3).unwrap();
    assert!(curve.ssr() <= 1e-18);
    assert!(curve.slopes().iter().all(|s| s.abs() <= 1e-9));
}

#[test]
fn a_corner_between_two_values_of_x_is_found() {
    // The corner at 3.3 lies between 3.0 and 3.5.
    let x: Vec<f64> = (0..=20).map(|i| f64::from(i) * 0.5).collect();
    let y: Vec<f64> = x.iter().map(|&v| (v - 3.3).abs()).collect();
    let curve = pwlf::fit(&x, &y, 2).unwrap();
    assert!(
        (curve.breaks()[1] - 3.3).abs() <= 1e-9,
        "{:?}",
        curve.breaks()
    );
    assert!(curve.ssr() <= 1e-18);
    assert!((curve.slopes()[0] + 1.0).abs() <= 1e-9 && (curve.slopes()[1] - 1.0).abs() <= 1e-9);
}

#[test]
fn dates_in_seconds() {
    // Sixty days from 1.7e9 seconds, rising until day 20.5 and then falling.
    let day = 86_400.0;
    let x: Vec<f64> = (0..60).map(|i| 1.7e9 + f64::from(i) * day).collect();
    let y: Vec<f64> = (0..60)
        .map(|i| {
            let d = f64::from(i);
            if d < 20.5 { 2.0 * d } else { 41.0 - (d - 20.5) }
        })
        .collect();
    let curve = pwlf::fit(&x, &y, 2).unwrap();
    assert!(
        (curve.breaks()[1] - (1.7e9 + 20.5 * day)).abs() <= 1e-3,
        "{:?}",
        curve.breaks()
    );
    assert!(curve.ssr() <= 1e-12, "{}", curve.ssr());
    assert_eq!((curve.breaks()[0], curve.breaks()[2]), (x[0], x[59]));
}

#[test]
fn one_line_is_least_squares() {
    let x: Vec<f64> = (0..25).map(|i| f64::from(i).powf(1.3) + 3.0).collect();
    let y: Vec<f64> = x.iter().map(|&v| (v * 0.4).cos() * 5.0 + v * 0.2).collect();
    let curve = pwlf::fit(&x, &y, 1).unwrap();
    let (intercept, slope) = line_fit(&x, &y);
    assert!((curve.slopes()[0] - slope).abs() <= 1e-12 * (1.0 + slope.abs()));
    assert!((curve.intercepts()[0] - intercept).abs() <= 1e-12 * (1.0 + intercept.abs()));
}

#[test]
fn the_end_lines_go_on_past_the_data() {
    let x = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0];
    let y = [0.0, 1.0, 2.0, 2.0, 2.0, 2.0];
    let curve = pwlf::fit(&x, &y, 2).unwrap();
    assert!((curve.predict(-3.0) + 3.0).abs() <= 1e-9);
    assert!((curve.predict(100.0) - 2.0).abs() <= 1e-9);
    // At a breakpoint both lines meet.
    let b = curve.breaks()[1];
    assert!((curve.predict(b) - curve.heights()[1]).abs() <= 1e-12);
}

#[test]
fn as_many_lines_as_the_points_allow() {
    let x = [0.0, 1.0, 1.0, 2.0, 3.0];
    let y = [1.0, 0.0, 2.0, 5.0, 4.0];
    // Four distinct values: three lines through the points, or their mean where x repeats.
    let curve = pwlf::fit(&x, &y, 3).unwrap();
    assert!((curve.ssr() - 2.0).abs() <= 1e-12, "{}", curve.ssr());
    assert_eq!(curve.breaks(), [0.0, 1.0, 2.0, 3.0]);
}

#[test]
fn choose_takes_the_least_criterion() {
    // Data with more or less noise, where the criterion picks different numbers of lines.
    let x: Vec<f64> = (0..60).map(|i| f64::from(i) / 6.0).collect();
    let noise =
        |i: usize, seed: usize| (((i + 3) * (seed * 7919 + 104_729)) % 1009) as f64 / 1009.0 - 0.5;
    let n = x.len() as f64;
    // A coarser search than the default, for time: the same for both.
    let search = Search::new().between(3);
    let mut picked = Vec::new();
    for seed in 0..12 {
        let level = [0.01, 0.1, 0.3, 1.0][seed % 4];
        let y: Vec<f64> = x
            .iter()
            .enumerate()
            .map(|(i, &v)| (v - 3.0).abs() + 0.4 * (v - 7.0).max(0.0) + level * noise(i, seed))
            .collect();
        let bic = |k: usize| {
            let ssr = search.fit(&x, &y, k).unwrap().ssr();
            n * (ssr / n).ln() + 2.0 * k as f64 * n.ln()
        };
        let least = (1..=5).min_by(|&a, &b| bic(a).total_cmp(&bic(b))).unwrap();
        let chosen = search.choose(&x, &y, 5).unwrap();
        assert_eq!(chosen.segments(), least, "seed {seed}");
        picked.push(least);
    }
    assert!(picked.iter().any(|&k| k != picked[0]), "{picked:?}");
}

#[test]
fn choose_does_not_depend_on_the_scale_of_y() {
    // Where an error in the units of y would square to 0 or to infinity.
    let x: Vec<f64> = (0..30).map(f64::from).collect();
    let shape: Vec<f64> = x
        .iter()
        .map(|&v| (v - 12.0).abs() + 0.1 * (v * 7.0).sin())
        .collect();
    let search = Search::new().between(3);
    let unscaled = search.choose(&x, &shape, 4).unwrap();
    assert!(unscaled.segments() > 1);
    for factor in [1e-300, 1e-200, 1e-165, 1e-100, 1e100, 1e160, 1e200, 1e300] {
        let y: Vec<f64> = shape.iter().map(|v| v * factor).collect();
        let chosen = search.choose(&x, &y, 4).unwrap();
        assert_eq!(chosen.segments(), unscaled.segments(), "{factor:e}");
        for (a, b) in chosen.breaks().iter().zip(unscaled.breaks()) {
            assert!((a - b).abs() <= 1e-9, "{factor:e}: {:?}", chosen.breaks());
        }
    }
}

#[test]
fn choose_does_not_split_lines_that_fit_exactly() {
    let x: Vec<f64> = (0..40).map(f64::from).collect();
    let y: Vec<f64> = x.iter().map(|&v| (v - 13.0).abs()).collect();
    assert_eq!(Search::new().choose(&x, &y, 6).unwrap().segments(), 2);
}

#[test]
fn choose_finds_how_many_lines_there_are() {
    // Three lines, a little noise from a fixed sequence.
    let x: Vec<f64> = (0..90).map(|i| f64::from(i) / 9.0).collect();
    let noise = |i: usize| ((i * 7919) % 101) as f64 / 101.0 - 0.5;
    let y: Vec<f64> = x
        .iter()
        .enumerate()
        .map(|(i, &v)| v.min(4.0) - 2.0 * (v - 7.0).max(0.0) + 0.02 * noise(i))
        .collect();
    let chosen = Search::new().choose(&x, &y, 6).unwrap();
    assert_eq!(chosen.segments(), 3, "{:?}", chosen.breaks());
    // The criterion, from the curves of each number of lines.
    let n = x.len() as f64;
    let bic = |k: usize| {
        let ssr = pwlf::fit(&x, &y, k).unwrap().ssr();
        n * (ssr / n).ln() + 2.0 * k as f64 * n.ln()
    };
    let least = (1..=6).min_by(|&a, &b| bic(a).total_cmp(&bic(b))).unwrap();
    assert_eq!(least, 3);
}

#[test]
fn far_from_zero_and_far_apart() {
    // About 1.1e12, every 1/1024: values that f64 holds exactly.
    let start = 2f64.powi(40);
    let x: Vec<f64> = (0..30).map(|i| start + f64::from(i) / 1024.0).collect();
    let y: Vec<f64> = (0..30)
        .map(|i| 1e150 * (f64::from(i) - 10.0).abs())
        .collect();
    let sum: f64 = y.iter().map(|v| v * v).sum();
    let curve = pwlf::fit(&x, &y, 2).unwrap();
    assert!(
        (curve.breaks()[1] - x[10]).abs() <= 1e-6,
        "{:?}",
        curve.breaks()
    );
    assert!(
        curve.ssr() <= 1e-20 * sum,
        "{:e} against {:e}",
        curve.ssr(),
        sum
    );
    // From −10³⁰⁸ to about 10³⁰⁸: the spread of x is more than f64 can hold.
    let wide: Vec<f64> = (0..30)
        .map(|i| 2.0 * (f64::from(i) * 3.4e306 - 5e307))
        .collect();
    assert!((wide[29] - wide[0]).is_infinite());
    let curve = pwlf::fit(&wide, &y, 2).unwrap();
    assert!(
        (curve.breaks()[1] - wide[10]).abs() <= 1e-9 * 6.8e306,
        "{:?}",
        curve.breaks()
    );
    assert!(curve.ssr() <= 1e-20 * sum, "{:e}", curve.ssr());
    // Values of y a single subnormal apart: half of that range is nothing. The curve is the
    // one for 0 and 1, scaled: a rise to 1, then flat.
    let x4 = [0.0, 1.0, 2.0, 3.0];
    let unit = pwlf::fit(&x4, &[0.0, 1.0, 1.0, 1.0], 2).unwrap();
    let curve = pwlf::fit(&x4, &[0.0, 5e-324, 5e-324, 5e-324], 2).unwrap();
    assert_eq!(curve.breaks(), unit.breaks());
    for (h, u) in curve.heights().iter().zip(unit.heights()) {
        assert!((h - u * 5e-324).abs() <= 1e-323, "{curve:?} {unit:?}");
    }
    assert!(curve.ssr().is_finite(), "{curve:?}");
    let tiny: Vec<f64> = (0..30).map(|i| f64::from(i) * 1e-300).collect();
    let curve = pwlf::fit(&tiny, &y, 2).unwrap();
    assert!(
        (curve.breaks()[1] - 10e-300).abs() <= 1e-308,
        "{:?}",
        curve.breaks()
    );
}

#[test]
fn too_few_positions_asked_for() {
    // As many as the lines need, at least.
    let x: Vec<f64> = (0..20).map(f64::from).collect();
    let y: Vec<f64> = x.iter().map(|&v| (v - 7.0).abs()).collect();
    let curve = Search::new().max_positions(0).fit(&x, &y, 3).unwrap();
    assert_eq!(curve.segments(), 3);
}

#[test]
fn points_close_together_far_from_the_rest() {
    // 300 points within 0.001 of each other near 0.9, with a corner among them, and two
    // far away on the same lines: the sums over the cluster must keep their digits.
    let corner = 0.9 + 0.000_437;
    let mut x: Vec<f64> = (0..300).map(|i| 0.9 + f64::from(i) * 3.3e-6).collect();
    x.extend([0.0, 1.0]);
    let y: Vec<f64> = x.iter().map(|&v| (v - corner).abs()).collect();
    let sum: f64 = y.iter().map(|v| v * v).sum();
    let curve = pwlf::fit(&x, &y, 2).unwrap();
    assert!(
        curve.ssr() <= 1e-24 * sum,
        "{:e}, {:?}",
        curve.ssr(),
        curve.breaks()
    );
    assert!(
        (curve.breaks()[1] - corner).abs() <= 1e-9,
        "{:?}",
        curve.breaks()
    );
}
