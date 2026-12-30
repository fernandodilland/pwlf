//! On random data, what must hold whatever the points are.

// Lengths and counts of small test data, far below 2^53.
#![allow(clippy::cast_precision_loss)]

use proptest::prelude::*;

/// Points with x drawn from a few values, so that some repeat, or from a range.
fn points() -> impl Strategy<Value = (Vec<f64>, Vec<f64>)> {
    (2usize..60, any::<bool>()).prop_flat_map(|(n, repeat)| {
        let x = if repeat {
            prop::collection::vec((0u8..12).prop_map(f64::from), n).boxed()
        } else {
            prop::collection::vec(-1e3f64..1e3, n).boxed()
        };
        (x, prop::collection::vec(-50.0f64..50.0, n))
    })
}

fn spread(y: &[f64]) -> f64 {
    let mean = y.iter().sum::<f64>() / y.len() as f64;
    y.iter().map(|v| (v - mean) * (v - mean)).sum()
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(300))]

    #[test]
    fn a_curve_is_what_it_says((x, y) in points(), k in 1usize..5) {
        let mut u = x.clone();
        u.sort_by(f64::total_cmp);
        u.dedup();
        let curve = match pwlf::fit(&x, &y, k) {
            Ok(curve) => curve,
            Err(e) => {
                prop_assert_eq!(e, pwlf::Error::TooFewPoints { distinct: u.len(), segments: k });
                prop_assert!(u.len() < k + 1);
                return Ok(());
            }
        };
        let slack = 1e-9 * curve.ssr() + 1e-10 * spread(&y) + 1e-12;
        // Breakpoints from the least x to the greatest, increasing; k + 1 heights.
        let b = curve.breaks();
        prop_assert_eq!(b.len(), k + 1);
        prop_assert_eq!((b[0], b[k]), (u[0], u[u.len() - 1]));
        prop_assert!(b.windows(2).all(|p| p[0] < p[1]));
        prop_assert_eq!(curve.heights().len(), k + 1);
        // The error is that of the curve at the points.
        let again: f64 = x.iter().zip(&y).map(|(&a, &v)| (v - curve.predict(a)).powi(2)).sum();
        prop_assert!((again - curve.ssr()).abs() <= slack, "{} against {}", again, curve.ssr());
        // Least squares with those breakpoints gives the same.
        let same = pwlf::fit_with_breaks(&x, &y, b).unwrap();
        prop_assert!((same.ssr() - curve.ssr()).abs() <= slack);
        // Never worse than the best on the grid, nor than one line fewer.
        let grid = pwlf::Search::new().refine(false).fit(&x, &y, k).unwrap();
        prop_assert!(curve.ssr() <= grid.ssr() + slack);
        if k > 1 {
            let fewer = pwlf::fit(&x, &y, k - 1).unwrap();
            prop_assert!(curve.ssr() <= fewer.ssr() + slack, "{} against {}", curve.ssr(), fewer.ssr());
        }
    }

    #[test]
    fn moving_and_stretching_the_data_moves_the_curve(
        (x, y) in points(),
        k in 1usize..4,
        shift in -1e6f64..1e6,
        stretch in 0.01f64..100.0,
    ) {
        let Ok(curve) = pwlf::fit(&x, &y, k) else { return Ok(()) };
        let x2: Vec<f64> = x.iter().map(|&v| v * stretch + shift).collect();
        let y2: Vec<f64> = y.iter().map(|&v| v * 3.0 - 7.0).collect();
        let moved = pwlf::fit(&x2, &y2, k).unwrap();
        let slack = 1e-7 * curve.ssr() + 1e-9 * spread(&y);
        prop_assert!((moved.ssr() - 9.0 * curve.ssr()).abs() <= 9.0 * slack, "{} against {}", moved.ssr(), 9.0 * curve.ssr());
    }
}
