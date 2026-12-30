# pwlf

[English](../README.md) · **Español** · [Português](README.pt-BR.md) · [Français](README.fr.md) · [Deutsch](README.de.md) · [日本語](README.ja.md) · [简体中文](README.zh-CN.md)

[![Software License](https://img.shields.io/badge/license-MIT-brightgreen.svg?style=social)](../LICENSE)
[![crates.io version](https://img.shields.io/crates/v/pwlf?style=social&logo=rust)](https://crates.io/crates/pwlf)
[![crates.io downloads](https://img.shields.io/crates/d/pwlf?style=social&logo=rust)](https://crates.io/crates/pwlf)
[![docs.rs](https://img.shields.io/docsrs/pwlf?style=social&logo=docsdotrs)](https://docs.rs/pwlf)
[![CI](https://img.shields.io/github/actions/workflow/status/fernandodilland/pwlf/ci.yml?style=social&logo=githubactions&label=CI)](https://github.com/fernandodilland/pwlf/actions/workflows/ci.yml)

Ajusta a unos datos una función lineal por tramos y continua: unas cuantas rectas unidas
una tras otra, con los dobleces donde el error de mínimos cuadrados es menor. Por
ejemplo, desde dónde un servicio deja de escalar, dónde se satura un sensor o desde qué
temperatura sube el consumo.

Es una implementación independiente en Rust de la idea de
[pwlf](https://github.com/cjekel/piecewise_linear_fit_py), la librería de Python de
Charles Jekel. No es una traducción ni tiene relación con ella: el método es otro, sin azar,
y los mismos datos dan siempre la misma curva.

```text
levels off at 12.03 workers
  before: +948.7 requests/s per worker
  after:  -20.0 requests/s per worker
  at 40 workers, expect 10860 requests/s
lines chosen: 2
```

Son las peticiones por segundo de un servicio con 1 a 32 trabajadores, con datos de
ejemplo hechos con la forma que tiene una medición así
([`examples/saturation.rs`](../examples/saturation.rs)).

## Uso

```sh
cargo add pwlf
```

```rust
let curve = pwlf::fit(&workers, &rps, 2)?;
println!("levels off at {:.2} workers", curve.breaks()[1]);
println!("slopes {:?}", curve.slopes());
println!("at 40 workers, {:.0}", curve.predict(40.0));
```

| Para | Usa |
|---|---|
| La mejor curva de `k` rectas | `pwlf::fit(&x, &y, k)` |
| También cuántas rectas, por el criterio de información bayesiano | `Search::new().choose(&x, &y, max)` |
| Mínimos cuadrados con los dobleces que tú das | `pwlf::fit_with_breaks(&x, &y, &breaks)` |
| Una búsqueda más fina o más rápida | `Search::new().between(n).max_positions(m)` |
| La mejor exacta solo con dobleces en una rejilla | `Search::new().refine(false)` |

Una `Curve` da sus dobleces (`breaks`), alturas (`heights`), pendientes (`slopes`),
ordenadas al origen (`intercepts`), `predict(x)` y `ssr`, la suma de los cuadrados de los
residuos. Los puntos pueden venir en cualquier orden, con x repetidas y con x lejos del
cero, como tiempos en segundos.

## Cómo funciona

Con los dobleces fijos, la curva es un problema lineal de mínimos cuadrados. Lo difícil es
dónde ponerlos.

1. **En una rejilla, exacto.** La rejilla son las x distintas y 20 posiciones entre cada
   dos, 1,000 posiciones como mucho. Una programación dinámica encuentra la curva de menor
   error con los dobleces en la rejilla: en cada posición guarda el mejor error según la
   altura de la curva ahí, que es el mínimo de un conjunto de parábolas, y tira las que
   nunca pueden ser el mínimo (Maidstone, Fearnhead y Letchford, «Detecting changes in
   slope with an L0 penalty», J. Computational and Graphical Statistics, 2019).
2. **En cualquier lugar, afinado.** Con los demás fijos, el mejor lugar para un doblez se
   encuentra de forma exacta: en un valor de x, o donde se cruzan, dentro de un hueco, las
   dos rectas ajustadas por separado a cada lado de él (Hudson, «Fitting segmented curves
   whose join points have to be estimated», JASA, 1966). Cada doblez, por turno, se mueve
   a su mejor lugar. Las mejores curvas de una rejilla más gruesa, con cada doblez en cada
   lugar donde puede estar, se afinan igual, y la mejor de todas es la respuesta.

Los costos de las rectas salen de sumas acumuladas que se llevan en aritmética doble-doble,
para que datos largos y x como 1.7 × 10⁹ no pierdan cifras. La solución final usa
rotaciones de Givens.

## Cómo se prueba

Contra referencias hechas aparte de la librería, guardadas en `tests/data` con el script
que las hizo, `references.py`:

| Contra | Casos | Resultado |
|---|---|---|
| Todas las combinaciones de posiciones de la rejilla, por fuerza bruta con NumPy | 60 | el mismo error mínimo, con diferencia menor a 10⁻⁹ |
| El óptimo verdadero con dobleces en cualquier lugar: todas las estructuras de Hudson (1966), resueltas con NumPy | 100 | el mismo, con diferencia menor a 10⁻¹³ |
| [pwlf](https://pypi.org/project/pwlf/) 2.7.0, la mejor de cinco semillas | 110 | nunca peor; mejor en 13, hasta por 21 % |
| `numpy.linalg.lstsq` con los dobleces dados | 40 | las mismas alturas y el mismo error, con diferencia menor a 10⁻⁸ |

El óptimo verdadero solo se puede encontrar por fuerza bruta con pocos datos: esos casos
tienen de 8 a 14 puntos y de 2 a 4 rectas. Los casos de pwlf tienen de 12 a 250 puntos y de
2 a 6 rectas. De ellos, 40 óptimos y 30 casos de pwlf se hicieron después de elegir los
valores por omisión, con otras formas de datos, para comprobarlos. Las cinco semillas de
pwlf no coincidieron en 47 de los 110 casos, hasta por 35 %.

Con datos al azar se comprueba que el error es el de la curva, que los dobleces abarcan los
datos, que más rectas nunca ajustan peor y que mover y estirar los datos cambia el error
como debe.

## Rapidez

En una máquina compartida de cuatro núcleos, con `--release` y los valores por omisión:

| Puntos | Rectas | Tiempo |
|---|---|---|
| 100 | 5 | 0.21 s |
| 1,000 | 3 | 0.12 s |
| 1,000 | 8 | 0.63 s |
| 10,000 | 8 | 1.1 s |
| 100,000 | 3 | 2.4 s |
| 100,000 | 8 | 4.2 s |

El tiempo crece más con el número de posiciones y de rectas que con el de puntos. En la
misma máquina, una corrida de pwlf, con una semilla, tardó 80 s en los 60 casos de 12 a 40
puntos y 68 s en los 20 casos de 60 a 250 puntos; esta librería tardó 3.1 s y 7.6 s.

## Lo que no hace

- **No demuestra el óptimo en cualquier lugar.** En la rejilla es exacto. Fuera de ella,
  el afinado encontró el óptimo verdadero en los 100 casos donde se conoce, pero es una
  búsqueda local desde muchos inicios, y puede haber datos donde no lo encuentre. Los
  mismos datos al revés (−x) deberían dar el mismo error: de 174 casos al azar, de 8 a 207
  puntos y 2 a 6 rectas, uno salió distinto, por 7 × 10⁻⁵ del error.
- **Solo mínimos cuadrados:** sin pesos, sin pérdidas robustas, sin tramos de mayor grado,
  sin saltos en la curva, sin forzarla a pasar por un punto.
- **Sin estadística:** sin errores estándar, valores p ni intervalos para los dobleces.
  Para eso, pwlf o el paquete de R
  [segmented](https://cran.r-project.org/package=segmented).
- **Una sola variable.** Para cambios de nivel y no de pendiente conviene una librería de
  puntos de cambio; para una curva suave, un spline.
- **Cada recta tiene al menos dos valores distintos de x**, contando sus extremos, para que
  quede determinada.
- **Los errores que difieren en menos de unas 10⁻¹² veces la suma de los cuadrados de y se
  toman como iguales.** Un detalle mucho más chico que el resto de los datos, como un
  doblez entre puntos separados 10⁻⁶ junto a otros separados 1, puede escaparse.

## Versión mínima de Rust

Rust 1.88.

## Cómo contribuir

Los reportes de errores, las ideas y los pull requests son bienvenidos. Lee primero
[CONTRIBUTING.md](../CONTRIBUTING.md) y usa
[Discussions](https://github.com/fernandodilland/pwlf/discussions) para las preguntas.

## Licencia

[pwlf](https://github.com/fernandodilland/pwlf) se publica con la [licencia MIT](../LICENSE).
Copyright (c) 2026 [Fernando Dilland](https://github.com/fernandodilland).
