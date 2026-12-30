//! Breakpoints anywhere, against references made apart from this crate:
//!
//! - `exact.json` and `exact_more.json`: the true least error, as the least over every
//!   structure (each breakpoint at a value of x, or inside a gap with the lines at its
//!   sides crossing there, Hudson 1966), each solved by `numpy.linalg.lstsq`;
//! - `pwlf.json`, `pwlf_more.json` and `pwlf_big.json`: pwlf 2.7.0 for Python, the best of
//!   five seeds.
//!
//! The defaults were chosen on `exact.json`, `pwlf.json` and `pwlf_big.json`; the `_more`
//! files came after, with other seeds and other kinds of data, to check them.

// Lengths and counts of small test data, far below 2^53.
#![allow(clippy::cast_precision_loss)]

use serde_json::Value;

fn numbers(value: &Value) -> Vec<f64> {
    value
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_f64().unwrap())
        .collect()
}

fn cases(name: &str) -> Vec<Value> {
    let path = format!("{}/tests/data/{name}", env!("CARGO_MANIFEST_DIR"));
    let all: Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    all["cases"].as_array().unwrap().clone()
}

fn spread(y: &[f64]) -> f64 {
    let mean = y.iter().sum::<f64>() / y.len() as f64;
    y.iter().map(|v| (v - mean) * (v - mean)).sum()
}

#[test]
fn the_least_error_is_found_with_breakpoints_anywhere() {
    for name in ["exact.json", "exact_more.json"] {
        let all = cases(name);
        assert!(all.len() >= 40);
        for (i, case) in all.iter().enumerate() {
            let (x, y) = (numbers(&case["x"]), numbers(&case["y"]));
            let k = usize::try_from(case["segments"].as_u64().unwrap()).unwrap();
            let exact = case["exact"].as_f64().unwrap();
            let curve = pwlf::fit(&x, &y, k).unwrap();
            let slack = 1e-9 * exact + 1e-13 * spread(&y);
            // Not above it: the search found it. Not below it: the reference is the least.
            assert!(
                (curve.ssr() - exact).abs() <= slack,
                "{name} {i}: {} lines, {} against {exact}, {:?} against {:?}",
                k,
                curve.ssr(),
                curve.breaks(),
                numbers(&case["breaks"])
            );
        }
    }
}

#[test]
fn never_worse_than_the_best_of_five_runs_of_pwlf() {
    for name in ["pwlf.json", "pwlf_more.json", "pwlf_big.json"] {
        let all = cases(name);
        assert!(all.len() >= 20);
        for (i, case) in all.iter().enumerate() {
            let (x, y) = (numbers(&case["x"]), numbers(&case["y"]));
            let k = usize::try_from(case["segments"].as_u64().unwrap()).unwrap();
            let theirs = numbers(&case["pwlf"])
                .into_iter()
                .fold(f64::INFINITY, f64::min);
            let ours = pwlf::fit(&x, &y, k).unwrap().ssr();
            assert!(
                ours <= theirs * (1.0 + 1e-9) + 1e-13 * spread(&y),
                "{name} {i}: {k} lines, {ours} against {theirs}"
            );
        }
    }
}
