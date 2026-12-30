//! With the breakpoints given, the heights and the error are those of least squares
//! (`tests/data/breaks.json`, from `numpy.linalg.lstsq` on the same basis): with repeated
//! x, with dates in seconds, with points past the first and last breakpoints, and with y
//! far from zero.

use serde_json::Value;

fn numbers(value: &Value) -> Vec<f64> {
    value
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_f64().unwrap())
        .collect()
}

#[test]
fn heights_and_error_are_those_of_least_squares() {
    let text = std::fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/data/breaks.json"
    ))
    .unwrap();
    let all: Value = serde_json::from_str(&text).unwrap();
    let cases = all["cases"].as_array().unwrap();
    assert!(cases.len() >= 40);
    for (i, case) in cases.iter().enumerate() {
        let (x, y) = (numbers(&case["x"]), numbers(&case["y"]));
        let breaks = numbers(&case["breaks"]);
        let heights = numbers(&case["heights"]);
        let (ssr, sst) = (case["ssr"].as_f64().unwrap(), case["sst"].as_f64().unwrap());
        let curve = pwlf::fit_with_breaks(&x, &y, &breaks).unwrap();
        assert_eq!(curve.breaks(), breaks.as_slice(), "case {i}");
        assert!(
            (curve.ssr() - ssr).abs() <= 1e-9 * ssr + 1e-12 * sst,
            "case {i}: {} against {ssr}",
            curve.ssr()
        );
        let size = y.iter().fold(0.0f64, |m, v| m.max(v.abs()));
        for (ours, theirs) in curve.heights().iter().zip(&heights) {
            assert!(
                (ours - theirs).abs() <= 1e-8 * (size + theirs.abs()),
                "case {i}: {ours} against {theirs}"
            );
        }
        // The curve goes through the heights, and its error is the sum of its residuals.
        let again: f64 = x
            .iter()
            .zip(&y)
            .map(|(&a, &b)| (b - curve.predict(a)).powi(2))
            .sum();
        assert!(
            (again - ssr).abs() <= 1e-8 * ssr + 1e-11 * sst,
            "case {i}: {again} against {ssr}"
        );
    }
}
