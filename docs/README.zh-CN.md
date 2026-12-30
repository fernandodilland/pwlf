# pwlf

[English](../README.md) · [Español](README.es.md) · [Português](README.pt-BR.md) · [Français](README.fr.md) · [Deutsch](README.de.md) · [日本語](README.ja.md) · **简体中文**

[![Software License](https://img.shields.io/badge/license-MIT-brightgreen.svg?style=social)](../LICENSE)
[![crates.io version](https://img.shields.io/crates/v/pwlf?style=social&logo=rust)](https://crates.io/crates/pwlf)
[![crates.io downloads](https://img.shields.io/crates/d/pwlf?style=social&logo=rust)](https://crates.io/crates/pwlf)
[![docs.rs](https://img.shields.io/docsrs/pwlf?style=social&logo=docsdotrs)](https://docs.rs/pwlf)
[![CI](https://img.shields.io/github/actions/workflow/status/fernandodilland/pwlf/ci.yml?style=social&logo=githubactions&label=CI)](https://github.com/fernandodilland/pwlf/actions/workflows/ci.yml)

用连续的分段线性函数拟合数据：几条首尾相连的直线，转折点放在最小二乘误差最小的位置。例如，可以找出服务从哪里开始不再随规模增长，传感器在哪里饱和，或者从什么温度开始能耗上升。

这是对 Charles Jekel 的 Python 库 [pwlf](https://github.com/cjekel/piecewise_linear_fit_py) 的思路的独立 Rust 实现。它不是移植版，与原库也没有关联：它用的是另一种方法，没有随机性，同样的数据总是得到同样的曲线。

```text
levels off at 12.03 workers
  before: +948.7 requests/s per worker
  after:  -20.0 requests/s per worker
  at 40 workers, expect 10860 requests/s
lines chosen: 2
```

这是一个服务在有 1 到 32 个工作进程时每秒处理的请求数。示例数据是仿照这类测量的常见形状编写的（[`examples/saturation.rs`](../examples/saturation.rs)）。

## 用法

```sh
cargo add pwlf
```

```rust
let curve = pwlf::fit(&workers, &rps, 2)?;
println!("levels off at {:.2} workers", curve.breaks()[1]);
println!("slopes {:?}", curve.slopes());
println!("at 40 workers, {:.0}", curve.predict(40.0));
```

| 想要 | 请用 |
|---|---|
| 由 `k` 条直线组成的最佳曲线 | `pwlf::fit(&x, &y, k)` |
| 直线的条数也由贝叶斯信息准则决定 | `Search::new().choose(&x, &y, max)` |
| 用你给定的转折点做最小二乘 | `pwlf::fit_with_breaks(&x, &y, &breaks)` |
| 更精细或更快的搜索 | `Search::new().between(n).max_positions(m)` |
| 转折点只取网格位置时的精确最优解 | `Search::new().refine(false)` |

`Curve` 会给出转折点 `breaks`、高度 `heights`、斜率 `slopes`、截距 `intercepts`、`predict(x)`，以及残差平方和 `ssr`。数据点可以按任意顺序给出，x 可以重复，也可以离零很远，例如以秒表示的时间。

## 工作原理

转折点固定之后，求曲线就是一个线性最小二乘问题。难的是把转折点放在哪里。

1. **在网格上，精确求解。** 网格由所有不同的 x，以及每两个相邻的 x 之间的 20 个位置组成，最多 1,000 个位置。动态规划会找出转折点都在网格上的曲线中误差最小的那一条：在每个位置，它把最小误差保存为曲线在该处高度的函数，也就是一组抛物线的最小值，并去掉那些永远不可能成为最小值的抛物线（Maidstone、Fearnhead 和 Letchford，“Detecting changes in slope with an L0 penalty”，J. Computational and Graphical Statistics，2019）。
2. **在任意位置，继续细化。** 其他转折点固定时，一个转折点的最佳位置可以精确求出：要么在某个 x 的值上，要么在两个相邻的 x 之间，即两侧分别拟合的两条直线在这段间隔内的交点（Hudson，“Fitting segmented curves whose join points have to be estimated”，JASA，1966）。各个转折点轮流移动到自己的最佳位置。在更粗的网格上，让每个转折点依次取它可能的每个位置，由此得到的最佳曲线也用同样的方式细化，所有曲线中最好的一条就是答案。

各条直线的代价由前缀和算出，前缀和以 double-double 算术保存，因此即使数据很长，或者 x 大到 1.7 × 10⁹ 这样，也不会丢失有效数字。最后一步求解使用 Givens 旋转。

## 它是如何测试的

与独立于本 crate 制作的参考结果比较。参考结果保存在 `tests/data` 中，生成它们的脚本 `references.py` 也在那里：

| 比较对象 | 案例数 | 结果 |
|---|---|---|
| 网格位置的所有组合，用 NumPy 穷举 | 60 | 最小误差相同，相差不超过 10⁻⁹ |
| 转折点可在任意位置时的真正最优解：Hudson (1966) 的所有结构，用 NumPy 求解 | 100 | 相同，相差不超过 10⁻¹³ |
| [pwlf](https://pypi.org/project/pwlf/) 2.7.0，取五个种子中最好的结果 | 110 | 从不更差；有 13 个更好，最多好 21% |
| 给定转折点的 `numpy.linalg.lstsq` | 40 | 高度和误差都相同，相差不超过 10⁻⁸ |

只有数据很少时，才能用穷举找到真正的最优解：这些案例有 8 到 14 个点、2 到 4 条直线。与 pwlf 比较的案例有 12 到 250 个点、2 到 6 条直线。其中 40 个最优解案例和 30 个 pwlf 案例是在选定默认值之后，用其他形状的数据制作的，用来检验这些默认值。在 110 个案例中，有 47 个案例的五个 pwlf 种子结果不一致，相差最多达 35%。

用随机数据检查：误差确实是该曲线的误差，转折点覆盖整个数据范围，直线更多时拟合从不变差，平移和拉伸数据时误差按应有的方式变化。

## 速度

在一台四核共享机器上，使用 `--release` 和默认值：

| 点数 | 直线数 | 时间 |
|---|---|---|
| 100 | 5 | 0.21 秒 |
| 1,000 | 3 | 0.12 秒 |
| 1,000 | 8 | 0.63 秒 |
| 10,000 | 8 | 1.1 秒 |
| 100,000 | 3 | 2.4 秒 |
| 100,000 | 8 | 4.2 秒 |

时间主要随位置数和直线数增长，受点数的影响较小。在同一台机器上，用一个种子运行一次 pwlf，12 到 40 个点的 60 个案例用了 80 秒，60 到 250 个点的 20 个案例用了 68 秒；本 crate 分别用了 3.1 秒和 7.6 秒。

## 它不做什么

- **任意位置的最优性没有得到证明。** 在网格上，结果是精确的。在网格之外，对于已知真正最优解的全部 100 个案例，细化都找到了它，但这是从许多起点出发的局部搜索，可能有些数据会让它错过最优解。把同样的数据左右翻转（−x），误差应当相同：在 174 个随机案例中（8 到 207 个点，2 到 6 条直线），有一个不同，差值为误差的 7 × 10⁻⁵。
- **只有最小二乘：** 没有权重，没有稳健损失函数，没有更高次的分段，没有让曲线跳变的断点，也不能强制曲线经过某个点。
- **没有统计量：** 不提供转折点的标准误差、p 值或区间。需要这些时，请用 pwlf 或 R 包 [segmented](https://cran.r-project.org/package=segmented)。
- **只有一个变量。** 如果变化的是水平而不是斜率，变点检测库更合适；如果要平滑的曲线，请用样条。
- **每条直线至少有两个不同的 x 值**，包括它的端点，这样直线才能确定。
- **如果误差之差小于 y 的平方和的大约 10⁻¹²，就视为相等。** 比其余数据细微得多的细节可能会被漏掉，例如在间距为 1 的点旁边，有一些间距为 10⁻⁶ 的点，而转角就在它们之间。

## 最低支持的 Rust 版本

Rust 1.88。

## 参与贡献

欢迎提交 bug 报告、想法和 pull request。请先阅读 [CONTRIBUTING.md](../CONTRIBUTING.md)，有问题请到 [Discussions](https://github.com/fernandodilland/pwlf/discussions) 提问。

## 许可证

[pwlf](https://github.com/fernandodilland/pwlf) 基于 [MIT 许可证](../LICENSE)发布。Copyright (c) 2026 [Fernando Dilland](https://github.com/fernandodilland)。
