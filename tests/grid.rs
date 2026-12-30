//! On a grid of positions, the search finds the least error exactly: the same as trying
//! every combination of breakpoints (`tests/data/grid.json`, made by brute force with
//! numpy).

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
fn the_search_on_the_grid_is_exact() {
    let text =
        std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/grid.json"))
            .unwrap();
    let all: Value = serde_json::from_str(&text).unwrap();
    let cases = all["cases"].as_array().unwrap();
    assert!(cases.len() >= 60);
    for (i, case) in cases.iter().enumerate() {
        let (x, y) = (numbers(&case["x"]), numbers(&case["y"]));
        let segments = usize::try_from(case["segments"].as_u64().unwrap()).unwrap();
        let between = usize::try_from(case["between"].as_u64().unwrap()).unwrap();
        let (ssr, sst) = (case["ssr"].as_f64().unwrap(), case["sst"].as_f64().unwrap());
        let curve = pwlf::Search::new()
            .between(between)
            .refine(false)
            .fit(&x, &y, segments)
            .unwrap();
        let slack = 1e-9 * ssr + 1e-12 * sst + 1e-24;
        assert!(
            (curve.ssr() - ssr).abs() <= slack,
            "case {i}: {} lines, {} against {ssr}, breaks {:?} against {:?}",
            segments,
            curve.ssr(),
            curve.breaks(),
            numbers(&case["breaks"])
        );
        // Refining can only lower it.
        let refined = pwlf::Search::new()
            .between(between)
            .fit(&x, &y, segments)
            .unwrap();
        assert!(refined.ssr() <= curve.ssr() + slack, "case {i}");
    }
}

#[test]
fn with_fewer_positions_than_values_of_x() {
    // 9 positions out of 40 distinct x, evenly by rank: every pair of inner breakpoints
    // among them, by least squares with the breakpoints given.
    for shape in 0..4 {
        let x: Vec<f64> = (0..40).map(|i| f64::from(i).powf(1.1)).collect();
        let y: Vec<f64> = x
            .iter()
            .map(|&v| match shape {
                0 => (v * 0.3).sin(),
                1 => (v - 20.0).abs(),
                2 => (v / 9.0).floor(),
                _ => v.sqrt() * (v * 0.7).cos(),
            })
            .collect();
        let at: Vec<f64> = (0..9).map(|i| x[i * 39 / 8]).collect();
        let mut least = f64::INFINITY;
        for a in 1..8 {
            for b in a + 1..8 {
                if let Ok(curve) = pwlf::fit_with_breaks(&x, &y, &[at[0], at[a], at[b], at[8]]) {
                    least = least.min(curve.ssr());
                }
            }
        }
        let search = pwlf::Search::new().max_positions(9).refine(false);
        let curve = search.fit(&x, &y, 3).unwrap();
        assert!(
            (curve.ssr() - least).abs() <= 1e-9 * least + 1e-12,
            "shape {shape}: {} against {least}",
            curve.ssr()
        );
        assert!(
            curve.breaks().iter().all(|b| at.contains(b)),
            "{:?}",
            curve.breaks()
        );
        // Refined, it can only be better.
        let refined = pwlf::Search::new().max_positions(9).fit(&x, &y, 3).unwrap();
        assert!(refined.ssr() <= least * (1.0 + 1e-12));
    }
}
