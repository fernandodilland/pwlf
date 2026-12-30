//! Where a service stops scaling: requests per second with 1 to 32 workers. The curve rises,
//! then levels off; the breakpoint of two lines says where. The data are made up for the
//! example, in the shape that such a measurement has.

fn main() -> Result<(), pwlf::Error> {
    let workers: Vec<f64> = (1..=32).map(f64::from).collect();
    // Example data: about 950 more per worker up to 12, then flat with a slow decline.
    let rps = [
        962.0, 1893.0, 2861.0, 3790.0, 4766.0, 5688.0, 6671.0, 7577.0, 8571.0, 9480.0, 10459.0,
        11378.0, 11402.0, 11351.0, 11390.0, 11322.0, 11338.0, 11279.0, 11301.0, 11240.0, 11262.0,
        11198.0, 11221.0, 11160.0, 11183.0, 11121.0, 11139.0, 11080.0, 11102.0, 11041.0, 11060.0,
        11001.0,
    ];

    let curve = pwlf::fit(&workers, &rps, 2)?;
    let slopes = curve.slopes();
    println!("levels off at {:.2} workers", curve.breaks()[1]);
    println!("  before: {:+.1} requests/s per worker", slopes[0]);
    println!("  after:  {:+.1} requests/s per worker", slopes[1]);
    println!(
        "  at 40 workers, expect {:.0} requests/s",
        curve.predict(40.0)
    );

    // How many lines the data call for, by the Bayesian information criterion.
    let chosen = pwlf::Search::new().choose(&workers, &rps, 5)?;
    println!("lines chosen: {}", chosen.segments());
    Ok(())
}
