# pwlf

[English](../README.md) · [Español](README.es.md) · [Português](README.pt-BR.md) · [Français](README.fr.md) · **Deutsch** · [日本語](README.ja.md) · [简体中文](README.zh-CN.md)

[![Software License](https://img.shields.io/badge/license-MIT-brightgreen.svg?style=social)](../LICENSE)
[![crates.io version](https://img.shields.io/crates/v/pwlf?style=social&logo=rust)](https://crates.io/crates/pwlf)
[![crates.io downloads](https://img.shields.io/crates/d/pwlf?style=social&logo=rust)](https://crates.io/crates/pwlf)
[![docs.rs](https://img.shields.io/docsrs/pwlf?style=social&logo=docsdotrs)](https://docs.rs/pwlf)
[![CI](https://img.shields.io/github/actions/workflow/status/fernandodilland/pwlf/ci.yml?style=social&logo=githubactions&label=CI)](https://github.com/fernandodilland/pwlf/actions/workflows/ci.yml)

Passt eine stetige, stückweise lineare Funktion an Daten an: ein paar aneinandergefügte Geraden, mit den
Knicken dort, wo der Fehler der kleinsten Quadrate am geringsten ist. Zum Beispiel: ab wann ein Dienst nicht
mehr skaliert, wo ein Sensor in die Sättigung geht oder ab welcher Temperatur der Verbrauch steigt.

Eine unabhängige Implementierung in Rust der Idee von
[pwlf](https://github.com/cjekel/piecewise_linear_fit_py), der Python-Bibliothek von Charles Jekel. Dieses
Crate ist keine Portierung und steht in keiner Verbindung zu ihr: Die Methode ist eine andere, ohne Zufall,
und dieselben Daten ergeben immer dieselbe Kurve.

```text
levels off at 12.03 workers
  before: +948.7 requests/s per worker
  after:  -20.0 requests/s per worker
  at 40 workers, expect 10860 requests/s
lines chosen: 2
```

Das sind die Anfragen pro Sekunde eines Dienstes mit 1 bis 32 Workern. Die Beispieldaten sind ausgedacht und
haben die Form, die eine solche Messung hat ([`examples/saturation.rs`](../examples/saturation.rs)).

## Verwendung

```sh
cargo add pwlf
```

```rust
let curve = pwlf::fit(&workers, &rps, 2)?;
println!("levels off at {:.2} workers", curve.breaks()[1]);
println!("slopes {:?}", curve.slopes());
println!("at 40 workers, {:.0}", curve.predict(40.0));
```

| Für | Nimm |
|---|---|
| Die beste Kurve aus `k` Geraden | `pwlf::fit(&x, &y, k)` |
| Auch die Zahl der Geraden, nach dem bayesschen Informationskriterium | `Search::new().choose(&x, &y, max)` |
| Kleinste Quadrate mit den Knicken, die du vorgibst | `pwlf::fit_with_breaks(&x, &y, &breaks)` |
| Eine feinere oder eine schnellere Suche | `Search::new().between(n).max_positions(m)` |
| Die exakt beste Kurve, nur mit Knicken auf einem Raster | `Search::new().refine(false)` |

Eine `Curve` liefert ihre Knicke (`breaks`), Höhen (`heights`), Steigungen (`slopes`), Achsenabschnitte
(`intercepts`), `predict(x)` und `ssr`, die Summe der quadrierten Residuen. Die Punkte können in beliebiger
Reihenfolge kommen, mit mehrfach vorkommenden x und mit x weit weg von null, etwa Zeiten in Sekunden.

## Wie es funktioniert

Stehen die Knicke fest, ist die Kurve ein lineares Kleinste-Quadrate-Problem. Schwierig ist, wo man sie
hinsetzt.

1. **Auf einem Raster, exakt.** Das Raster besteht aus allen verschiedenen x und 20 Positionen zwischen je
   zwei davon, höchstens 1.000 Positionen. Eine dynamische Programmierung findet die Kurve mit dem kleinsten
   Fehler, deren Knicke auf dem Raster liegen: An jeder Position merkt sie sich den besten Fehler als Funktion
   der Höhe, die die Kurve dort hat. Das ist das Minimum einer Menge von Parabeln, und die, die nie das
   Minimum sein können, verwirft sie (Maidstone, Fearnhead und Letchford, „Detecting changes in slope with an
   L0 penalty“, J. Computational and Graphical Statistics, 2019).
2. **An beliebiger Stelle, verfeinert.** Stehen die anderen fest, lässt sich die beste Stelle für einen Knick
   exakt finden: bei einem Wert von x oder dort, wo sich innerhalb einer Lücke die beiden Geraden schneiden,
   die auf jeder Seite von ihr getrennt angepasst wurden (Hudson, „Fitting segmented curves whose join points
   have to be estimated“, JASA, 1966). Ein Knick nach dem anderen rückt an seine beste Stelle. Die besten
   Kurven eines gröberen Rasters, mit jedem Knick an jeder Stelle, an der er liegen kann, werden genauso
   verfeinert, und die beste von allen ist die Antwort.

Die Kosten der Geraden kommen aus Präfixsummen in Double-Double-Arithmetik, damit lange Daten und x wie
1,7 × 10⁹ keine Stellen verlieren. Die abschließende Lösung verwendet Givens-Rotationen.

## Wie es getestet wird

Gegen Referenzen, die getrennt vom Crate erstellt wurden. Sie liegen in `tests/data`, zusammen mit dem Skript,
das sie erzeugt hat, `references.py`:

| Verglichen mit | Fälle | Ergebnis |
|---|---|---|
| Allen Kombinationen von Rasterpositionen, per Brute Force mit NumPy | 60 | derselbe kleinste Fehler, auf 10⁻⁹ genau |
| Dem wahren Optimum mit Knicken an beliebiger Stelle: allen Strukturen von Hudson (1966), mit NumPy gelöst | 100 | dasselbe, auf 10⁻¹³ genau |
| [pwlf](https://pypi.org/project/pwlf/) 2.7.0, dem besten aus fünf Seeds | 110 | nie schlechter; in 13 besser, um bis zu 21 % |
| `numpy.linalg.lstsq` mit vorgegebenen Knicken | 40 | dieselben Höhen und derselbe Fehler, auf 10⁻⁸ genau |

Das wahre Optimum lässt sich per Brute Force nur bei wenigen Daten finden: Diese Fälle haben 8 bis 14 Punkte
und 2 bis 4 Geraden. Die Fälle mit pwlf haben 12 bis 250 Punkte und 2 bis 6 Geraden. Davon entstanden 40
Optima und 30 Fälle mit pwlf erst, nachdem die Standardwerte gewählt waren, mit anderen Datenformen, um sie zu
prüfen. Die fünf Seeds von pwlf waren sich in 47 der 110 Fälle nicht einig, mit bis zu 35 % Unterschied.

Mit zufälligen Daten wird geprüft, dass der Fehler wirklich der der Kurve ist, dass die Knicke die Daten
umspannen, dass mehr Geraden nie schlechter passen und dass Verschieben und Strecken der Daten den Fehler so
ändert, wie es soll.

## Geschwindigkeit

Auf einer gemeinsam genutzten Maschine mit vier Kernen, mit `--release` und den Standardwerten:

| Punkte | Geraden | Zeit |
|---|---|---|
| 100 | 5 | 0,21 s |
| 1.000 | 3 | 0,12 s |
| 1.000 | 8 | 0,63 s |
| 10.000 | 8 | 1,1 s |
| 100.000 | 3 | 2,4 s |
| 100.000 | 8 | 4,2 s |

Die Zeit wächst stärker mit der Zahl der Positionen und der Geraden als mit der Zahl der Punkte. Auf derselben
Maschine brauchte ein Durchlauf von pwlf, mit einem Seed, 80 s für die 60 Fälle mit 12 bis 40 Punkten und 68 s
für die 20 Fälle mit 60 bis 250 Punkten; dieses Crate brauchte 3,1 s und 7,6 s.

## Was es nicht macht

- **Das Optimum an beliebiger Stelle ist nicht bewiesen.** Auf dem Raster ist es exakt. Außerhalb davon fand
  die Verfeinerung in allen 100 Fällen, in denen es bekannt ist, das wahre Optimum. Sie ist aber eine lokale
  Suche von vielen Startpunkten aus, und es kann Daten geben, bei denen sie es verfehlt. Dieselben Daten
  gespiegelt (−x) sollten denselben Fehler ergeben: Von 174 zufälligen Fällen mit 8 bis 207 Punkten und 2 bis
  6 Geraden wich einer ab, um 7 × 10⁻⁵ des Fehlers.
- **Nur kleinste Quadrate:** keine Gewichte, keine robusten Verlustfunktionen, keine Abschnitte höheren
  Grades, keine Sprünge in der Kurve, keine Kurve, die durch einen Punkt gezwungen wird.
- **Keine Statistik:** keine Standardfehler, p-Werte oder Intervalle für die Knicke. Dafür gibt es pwlf oder
  das R-Paket [segmented](https://cran.r-project.org/package=segmented).
- **Nur eine Variable.** Für Änderungen des Niveaus statt der Steigung ist eine Bibliothek zur
  Changepoint-Erkennung das bessere Werkzeug, für eine glatte Kurve ein Spline.
- **Jede Gerade hat mindestens zwei verschiedene Werte von x**, ihre Enden mitgezählt, damit sie bestimmt ist.
- **Fehler, die um weniger als etwa das 10⁻¹²-Fache der Summe der Quadrate von y auseinanderliegen, gelten als
  gleich.** Einzelheiten, die viel kleiner sind als der Rest der Daten, etwa ein Knick zwischen Punkten im
  Abstand von 10⁻⁶ neben anderen im Abstand von 1, können übersehen werden.

## Minimal unterstützte Rust-Version

Rust 1.88.

## Mitwirken

Fehlerberichte, Ideen und Pull Requests sind willkommen. Lies zuerst [CONTRIBUTING.md](../CONTRIBUTING.md) und
nutze die [Discussions](https://github.com/fernandodilland/pwlf/discussions) für Fragen.

## Lizenz

[pwlf](https://github.com/fernandodilland/pwlf) wird unter der [MIT-Lizenz](../LICENSE) veröffentlicht.
Copyright (c) 2026 [Fernando Dilland](https://github.com/fernandodilland).
