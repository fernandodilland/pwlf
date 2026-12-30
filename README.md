# pwlf

**English** · [Español](docs/README.es.md) · [Português](docs/README.pt-BR.md) · [Français](docs/README.fr.md) · [Deutsch](docs/README.de.md) · [日本語](docs/README.ja.md) · [简体中文](docs/README.zh-CN.md)

[![Software License](https://img.shields.io/badge/license-MIT-brightgreen.svg?style=social)](LICENSE)
[![crates.io version](https://img.shields.io/crates/v/pwlf?style=social&logo=rust)](https://crates.io/crates/pwlf)
[![crates.io downloads](https://img.shields.io/crates/d/pwlf?style=social&logo=rust)](https://crates.io/crates/pwlf)
[![docs.rs](https://img.shields.io/docsrs/pwlf?style=social&logo=docsdotrs)](https://docs.rs/pwlf)
[![CI](https://img.shields.io/github/actions/workflow/status/fernandodilland/pwlf/ci.yml?style=social&logo=githubactions&label=CI)](https://github.com/fernandodilland/pwlf/actions/workflows/ci.yml)

Fits a continuous piecewise linear function to data: a few lines joined end to end, with
the breakpoints where the least squares error is lowest. For example, where a service
stops scaling, where a sensor saturates, or from what temperature consumption rises.

An independent implementation in Rust of the idea of
[pwlf](https://github.com/cjekel/piecewise_linear_fit_py), the Python library by Charles
Jekel. It is not a port and is not affiliated with it: the method is another one, with no
randomness, and the same data always give the same curve.

```text
levels off at 12.03 workers
  before: +948.7 requests/s per worker
  after:  -20.0 requests/s per worker
  at 40 workers, expect 10860 requests/s
lines chosen: 2
```

That is the requests per second of a service with 1 to 32 workers, on example data made
up in the shape that such a measurement has
([`examples/saturation.rs`](examples/saturation.rs)).

## Usage

```sh
cargo add pwlf
```

```rust
let curve = pwlf::fit(&workers, &rps, 2)?;
println!("levels off at {:.2} workers", curve.breaks()[1]);
println!("slopes {:?}", curve.slopes());
println!("at 40 workers, {:.0}", curve.predict(40.0));
```

| To | Use |
|---|---|
| The best curve of `k` lines | `pwlf::fit(&x, &y, k)` |
| How many lines too, by the Bayesian information criterion | `Search::new().choose(&x, &y, max)` |
| Least squares with the breakpoints you give | `pwlf::fit_with_breaks(&x, &y, &breaks)` |
| A finer or a faster search | `Search::new().between(n).max_positions(m)` |
| The exact best with breakpoints on a grid only | `Search::new().refine(false)` |

A `Curve` gives its `breaks`, `heights`, `slopes`, `intercepts`, `predict(x)` and `ssr`,
the sum of squared residuals. The points can come in any order, with repeated x, and with
x far from zero, such as times in seconds.

## How it works

With the breakpoints fixed, the curve is a linear least squares problem. The hard part is
where to put them.

1. **On a grid, exactly.** The grid is each distinct x and 20 positions between each two,
   1,000 positions at most. A dynamic program finds the curve of least error whose
   breakpoints are on the grid: at each position it keeps the best error as a function of
   the height of the curve there, which is the least of a set of parabolas, and drops
   those that can never be the least (Maidstone, Fearnhead and Letchford, "Detecting
   changes in slope with an L0 penalty", J. Computational and Graphical Statistics, 2019).
2. **Anywhere, refined.** With the others fixed, the best place for one breakpoint can be
   found exactly: at a value of x, or where the two lines fitted apart on each side of a
   gap cross inside it (Hudson, "Fitting segmented curves whose join points have to be
   estimated", JASA, 1966). Each breakpoint in turn moves to its best place. The best
   curves of a coarser grid, with each breakpoint in each place it can be, are refined the
   same way, and the best curve of all is the answer.

The costs of the lines come from prefix sums kept in double-double arithmetic, so that
long data and x such as 1.7 × 10⁹ keep their digits. The last solve uses Givens rotations.

## How it is tested

Against references made apart from the crate, kept in `tests/data` with the script that
made them, `references.py`:

| Against | Cases | Result |
|---|---|---|
| Every combination of grid positions, by brute force with NumPy | 60 | the same least error, within 10⁻⁹ |
| The true optimum with breakpoints anywhere: every structure of Hudson (1966), solved by NumPy | 100 | the same, within 10⁻¹³ |
| [pwlf](https://pypi.org/project/pwlf/) 2.7.0, the best of five seeds | 110 | never worse; better in 13, by up to 21% |
| `numpy.linalg.lstsq` with the breakpoints given | 40 | the same heights and error, within 10⁻⁸ |

The true optimum can only be found by brute force for small data: those cases have 8 to 14
points and 2 to 4 lines. The pwlf cases have 12 to 250 points and 2 to 6 lines. Of them,
40 optima and 30 pwlf cases were made after the defaults were chosen, with other data
shapes, to check them. pwlf's five seeds disagreed in 47 of the 110 cases, by up to 35%.

Random data check that the error is that of the curve, that the breakpoints span the data,
that more lines never fit worse, and that moving and stretching the data changes the error
as it should.

## Speed

On a shared machine with four cores, `--release`, the defaults:

| Points | Lines | Time |
|---|---|---|
| 100 | 5 | 0.21 s |
| 1,000 | 3 | 0.12 s |
| 1,000 | 8 | 0.63 s |
| 10,000 | 8 | 1.1 s |
| 100,000 | 3 | 2.4 s |
| 100,000 | 8 | 4.2 s |

The time grows with the number of positions and of lines more than with the points. On
the same machine, one run of pwlf, with one seed, took 80 s for the 60 cases of 12 to 40
points and 68 s for the 20 cases of 60 to 250 points; this crate took 3.1 s and 7.6 s.

## What it does not do

- **The optimum anywhere is not proven.** On the grid it is exact. Off the grid the
  refining found the true optimum in all 100 cases where it is known, but it is a local
  search from many starts, and there can be data where it misses. The same data turned
  around (−x) should give the same error: of 174 random cases, of 8 to 207 points and 2
  to 6 lines, one differed, by 7 × 10⁻⁵ of the error.
- **Least squares only:** no weights, no robust losses, no lines of higher degree, no
  breaks where the curve jumps, no curve forced through a point.
- **No statistics:** no standard errors, p-values or intervals for the breakpoints. For
  them, pwlf or the R package
  [segmented](https://cran.r-project.org/package=segmented).
- **One variable.** For changes in level rather than in slope, a change point library is
  the better tool; for a smooth curve, a spline.
- **Each line has at least two distinct values of x**, counting its ends, so that it is
  determined.
- **Errors closer than about 10⁻¹² of the sum of the squares of y are taken as equal.**
  Detail far smaller than the rest of the data, such as a corner among points 10⁻⁶ apart
  next to others 1 apart, can be missed.

## Minimum supported Rust version

Rust 1.88.

## Contributing

Bug reports, ideas and pull requests are welcome. Read
[CONTRIBUTING.md](CONTRIBUTING.md) first, and use
[Discussions](https://github.com/fernandodilland/pwlf/discussions) for questions.

## License

[pwlf](https://github.com/fernandodilland/pwlf) is released under the [MIT license](LICENSE).
Copyright (c) 2026 [Fernando Dilland](https://github.com/fernandodilland).
