# pwlf

[English](../README.md) · [Español](README.es.md) · [Português](README.pt-BR.md) · [Français](README.fr.md) · [Deutsch](README.de.md) · **日本語** · [简体中文](README.zh-CN.md)

[![Software License](https://img.shields.io/badge/license-MIT-brightgreen.svg?style=social)](../LICENSE)
[![crates.io version](https://img.shields.io/crates/v/pwlf?style=social&logo=rust)](https://crates.io/crates/pwlf)
[![crates.io downloads](https://img.shields.io/crates/d/pwlf?style=social&logo=rust)](https://crates.io/crates/pwlf)
[![docs.rs](https://img.shields.io/docsrs/pwlf?style=social&logo=docsdotrs)](https://docs.rs/pwlf)
[![CI](https://img.shields.io/github/actions/workflow/status/fernandodilland/pwlf/ci.yml?style=social&logo=githubactions&label=CI)](https://github.com/fernandodilland/pwlf/actions/workflows/ci.yml)

連続な区分線形関数をデータに当てはめます。数本の直線を端でつなぎ、最小二乗誤差が最も小さくなる位置に折れ点を置きます。たとえば、サービスがどこからスケールしなくなるか、センサーがどこで飽和するか、気温が何度を超えると消費量が増えるかを調べられます。

Charles Jekel による Python ライブラリ [pwlf](https://github.com/cjekel/piecewise_linear_fit_py) の考え方を、Rust で独自に実装したものです。移植ではなく、元のライブラリとの関係もありません。手法は別のもので、ランダムな要素がなく、同じデータからはいつも同じ曲線が得られます。

```text
levels off at 12.03 workers
  before: +948.7 requests/s per worker
  after:  -20.0 requests/s per worker
  at 40 workers, expect 10860 requests/s
lines chosen: 2
```

これは、ワーカーが 1～32 個のサービスの、毎秒のリクエスト数です。データは、実際の測定で見られる形に合わせて作った例です（[`examples/saturation.rs`](../examples/saturation.rs)）。

## 使い方

```sh
cargo add pwlf
```

```rust
let curve = pwlf::fit(&workers, &rps, 2)?;
println!("levels off at {:.2} workers", curve.breaks()[1]);
println!("slopes {:?}", curve.slopes());
println!("at 40 workers, {:.0}", curve.predict(40.0));
```

| 目的 | 使うもの |
|---|---|
| 直線 `k` 本の最良の曲線 | `pwlf::fit(&x, &y, k)` |
| 直線の本数も、ベイズ情報量規準で決める | `Search::new().choose(&x, &y, max)` |
| 指定した折れ点での最小二乗法 | `pwlf::fit_with_breaks(&x, &y, &breaks)` |
| より細かい探索、またはより速い探索 | `Search::new().between(n).max_positions(m)` |
| 折れ点を格子上に限ったときの、厳密に最良の曲線 | `Search::new().refine(false)` |

`Curve` からは、折れ点 `breaks`、高さ `heights`、傾き `slopes`、切片 `intercepts`、`predict(x)`、残差平方和 `ssr` が得られます。点の順番は自由です。同じ x が何度あっても、秒単位の時刻のように x がゼロから遠く離れていても構いません。

## 仕組み

折れ点を固定すれば、曲線を求めるのは線形最小二乗問題です。難しいのは、折れ点をどこに置くかです。

1. **格子上では厳密に。** 格子は、異なる x の値すべてと、隣り合う値の間の 20 か所からなり、最大で 1,000 か所です。動的計画法で、折れ点が格子上にある曲線のうち誤差が最小のものを見つけます。それぞれの位置で、最小の誤差を、そこでの曲線の高さの関数として保持します。この関数は放物線の集まりの最小値で、決して最小にならない放物線は取り除きます（Maidstone、Fearnhead、Letchford「Detecting changes in slope with an L0 penalty」、J. Computational and Graphical Statistics、2019）。
2. **格子の外も含めて調整。** ほかの折れ点を固定すると、一つの折れ点の最良の位置は厳密に求められます。x の値のどれか、または、隣り合う値の間で、その両側に別々に当てはめた二本の直線が交わる点です（Hudson「Fitting segmented curves whose join points have to be estimated」、JASA、1966）。折れ点を一つずつ順番に、最良の位置へ動かします。より粗い格子で、各折れ点を置けるそれぞれの場所に置いた最良の曲線も同じように調整し、すべての中で最も良い曲線を答えとします。

直線のコストは、double-double 演算で保持する累積和から求めます。そのため、データが長くても、x が 1.7 × 10⁹ のような値でも、桁が失われません。最後の求解には Givens 回転を使います。

## テスト方法

クレートとは別に作った参照値と比べます。参照値は、それを作ったスクリプト `references.py` とともに `tests/data` にあります。

| 比較対象 | 件数 | 結果 |
|---|---|---|
| 格子上の位置のすべての組み合わせ（NumPy による総当たり） | 60 | 最小誤差が同じ（差は 10⁻⁹ 以内） |
| 折れ点をどこにでも置けるときの真の最適解。Hudson (1966) のすべての構造を NumPy で解いたもの | 100 | 同じ（差は 10⁻¹³ 以内） |
| [pwlf](https://pypi.org/project/pwlf/) 2.7.0 の、五つのシードの中で最良の結果 | 110 | 悪くなった例はなし。13 件ではより良く、その差は最大 21% |
| 折れ点を指定した `numpy.linalg.lstsq` | 40 | 高さも誤差も同じ（差は 10⁻⁸ 以内） |

真の最適解を総当たりで求められるのは、データが少ないときだけです。その例は 8～14 点、直線 2～4 本です。pwlf と比べた例は 12～250 点、直線 2～6 本です。このうち、最適解の 40 件と pwlf の 30 件は、デフォルト値を決めた後で、それを確かめるために別の形のデータから作りました。pwlf の五つのシードの結果は、110 件中 47 件で食い違い、その差は最大 35% でした。

ランダムなデータでは、誤差がその曲線の誤差と一致すること、折れ点がデータの範囲全体に及ぶこと、直線を増やしても当てはまりが悪くならないこと、データをずらしたり伸ばしたりすると誤差がそのとおりに変わることを確認します。

## 速度

四コアの共有マシンで、`--release` とデフォルト値を使ったときの時間です。

| 点 | 直線 | 時間 |
|---|---|---|
| 100 | 5 | 0.21 秒 |
| 1,000 | 3 | 0.12 秒 |
| 1,000 | 8 | 0.63 秒 |
| 10,000 | 8 | 1.1 秒 |
| 100,000 | 3 | 2.4 秒 |
| 100,000 | 8 | 4.2 秒 |

時間は、点の数よりも、位置の数と直線の本数に応じて増えます。同じマシンで pwlf を一つのシードで一回実行すると、12～40 点の 60 件に 80 秒、60～250 点の 20 件に 68 秒かかりました。このクレートでは 3.1 秒と 7.6 秒でした。

## できないこと

- **格子の外での最適性は証明されていません。** 格子上では厳密です。格子の外では、真の最適解が分かっている 100 件すべてで、調整によってその解を見つけました。ただし、これは多くの出発点からの局所探索なので、見つけられないデータもありえます。同じデータを左右逆（−x）にしても誤差は同じになるはずですが、8～207 点、直線 2～6 本のランダムな 174 件のうち、一件だけ、誤差の 7 × 10⁻⁵ だけ異なりました。
- **最小二乗法だけです。** 重み、ロバストな損失関数、次数の高い区間、曲線が跳ぶ箇所、指定した点を必ず通る曲線には対応していません。
- **統計量は求めません。** 折れ点の標準誤差、p 値、区間はありません。必要なら、pwlf か R のパッケージ [segmented](https://cran.r-project.org/package=segmented) を使ってください。
- **変数は一つです。** 傾きではなく水準の変化を調べるなら変化点検出のライブラリが、滑らかな曲線ならスプラインが向いています。
- **どの直線にも、両端を含めて、異なる x の値が少なくとも二つあります。** 直線が一つに定まるようにするためです。
- **誤差の差が y の二乗和の約 10⁻¹² より小さければ、同じとみなします。** 間隔 1 の点の隣に間隔 10⁻⁶ の点があり、そこに角があるときのように、データのほかの部分よりはるかに細かい特徴は見逃すことがあります。

## サポートする最小の Rust バージョン

Rust 1.88 です。

## コントリビューション

バグ報告、アイデア、プルリクエストを歓迎します。まず [CONTRIBUTING.md](../CONTRIBUTING.md) をお読みください。質問には [Discussions](https://github.com/fernandodilland/pwlf/discussions) をご利用ください。

## ライセンス

[pwlf](https://github.com/fernandodilland/pwlf) は [MIT ライセンス](../LICENSE)の下で公開されています。Copyright (c) 2026 [Fernando Dilland](https://github.com/fernandodilland).
