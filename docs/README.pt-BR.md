# pwlf

[English](../README.md) · [Español](README.es.md) · **Português** · [Français](README.fr.md) · [Deutsch](README.de.md) · [日本語](README.ja.md) · [简体中文](README.zh-CN.md)

[![Software License](https://img.shields.io/badge/license-MIT-brightgreen.svg?style=social)](../LICENSE)
[![crates.io version](https://img.shields.io/crates/v/pwlf?style=social&logo=rust)](https://crates.io/crates/pwlf)
[![crates.io downloads](https://img.shields.io/crates/d/pwlf?style=social&logo=rust)](https://crates.io/crates/pwlf)
[![docs.rs](https://img.shields.io/docsrs/pwlf?style=social&logo=docsdotrs)](https://docs.rs/pwlf)
[![CI](https://img.shields.io/github/actions/workflow/status/fernandodilland/pwlf/ci.yml?style=social&logo=githubactions&label=CI)](https://github.com/fernandodilland/pwlf/actions/workflows/ci.yml)

Ajusta aos dados uma função linear por partes e contínua: algumas retas unidas uma após a outra, com as dobras
onde o erro de mínimos quadrados é menor. Por exemplo, em que ponto um serviço deixa de escalar, onde um sensor
satura ou a partir de que temperatura o consumo sobe.

É uma implementação independente em Rust da ideia do [pwlf](https://github.com/cjekel/piecewise_linear_fit_py),
a biblioteca de Python de Charles Jekel. Não é um port nem tem ligação com ela: o método é outro, sem nada
aleatório, e os mesmos dados dão sempre a mesma curva.

```text
levels off at 12.03 workers
  before: +948.7 requests/s per worker
  after:  -20.0 requests/s per worker
  at 40 workers, expect 10860 requests/s
lines chosen: 2
```

São as requisições por segundo de um serviço com 1 a 32 workers, com dados de exemplo criados com a forma que
uma medição assim tem ([`examples/saturation.rs`](../examples/saturation.rs)).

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

| Para obter | Use |
|---|---|
| A melhor curva de `k` retas | `pwlf::fit(&x, &y, k)` |
| Também quantas retas, pelo critério de informação bayesiano | `Search::new().choose(&x, &y, max)` |
| Mínimos quadrados com as dobras que você indica | `pwlf::fit_with_breaks(&x, &y, &breaks)` |
| Uma busca mais fina ou mais rápida | `Search::new().between(n).max_positions(m)` |
| A melhor exata, só com dobras em uma grade | `Search::new().refine(false)` |

Uma `Curve` dá as dobras (`breaks`), as alturas (`heights`), as inclinações (`slopes`), os interceptos
(`intercepts`), `predict(x)` e `ssr`, a soma dos quadrados dos resíduos. Os pontos podem vir em qualquer ordem,
com x repetidos e com x longe do zero, como tempos em segundos.

## Como funciona

Com as dobras fixas, a curva é um problema linear de mínimos quadrados. O difícil é saber onde colocá-las.

1. **Em uma grade, de forma exata.** A grade é formada por cada x distinto e 20 posições entre cada dois, com
   1.000 posições no máximo. Uma programação dinâmica encontra a curva de menor erro com as dobras na grade: em
   cada posição, guarda o melhor erro em função da altura da curva ali, que é o mínimo de um conjunto de
   parábolas, e descarta as que nunca podem ser o mínimo (Maidstone, Fearnhead e Letchford, “Detecting changes
   in slope with an L0 penalty”, J. Computational and Graphical Statistics, 2019).
2. **Em qualquer lugar, com refinamento.** Com as outras fixas, o melhor lugar para uma dobra pode ser
   encontrado de forma exata: em um valor de x, ou onde se cruzam, dentro de um intervalo, as duas retas
   ajustadas separadamente de cada lado dele (Hudson, “Fitting segmented curves whose join points have to be
   estimated”, JASA, 1966). Cada dobra, uma de cada vez, vai para o seu melhor lugar. As melhores curvas de uma
   grade mais grossa, com cada dobra em cada lugar em que pode estar, são refinadas do mesmo modo, e a melhor de
   todas é a resposta.

Os custos das retas vêm de somas acumuladas mantidas em aritmética double-double, para que dados longos e x como
1,7 × 10⁹ não percam dígitos. A solução final usa rotações de Givens.

## Como é testado

Contra referências feitas à parte, guardadas em `tests/data` com o script que as gerou, `references.py`:

| Contra | Casos | Resultado |
|---|---|---|
| Todas as combinações de posições da grade, por força bruta com o NumPy | 60 | o mesmo erro mínimo, com diferença menor que 10⁻⁹ |
| O ótimo verdadeiro com dobras em qualquer lugar: todas as estruturas de Hudson (1966), resolvidas com o NumPy | 100 | o mesmo, com diferença menor que 10⁻¹³ |
| [pwlf](https://pypi.org/project/pwlf/) 2.7.0, a melhor de cinco sementes | 110 | nunca pior; melhor em 13, por até 21% |
| `numpy.linalg.lstsq` com as dobras dadas | 40 | as mesmas alturas e o mesmo erro, com diferença menor que 10⁻⁸ |

O ótimo verdadeiro só pode ser encontrado por força bruta com poucos dados: esses casos têm de 8 a 14 pontos e
de 2 a 4 retas. Os casos do pwlf têm de 12 a 250 pontos e de 2 a 6 retas. Deles, 40 ótimos e 30 casos do pwlf
foram feitos depois da escolha dos valores padrão, com outras formas de dados, para conferi-los. As cinco
sementes do pwlf não coincidiram em 47 dos 110 casos, com diferenças de até 35%.

Com dados aleatórios, verifica-se que o erro é o da curva, que as dobras abrangem os dados, que mais retas nunca
dão um ajuste pior e que mover e esticar os dados muda o erro como deveria.

## Velocidade

Em uma máquina compartilhada de quatro núcleos, com `--release` e os valores padrão:

| Pontos | Retas | Tempo |
|---|---|---|
| 100 | 5 | 0,21 s |
| 1.000 | 3 | 0,12 s |
| 1.000 | 8 | 0,63 s |
| 10.000 | 8 | 1,1 s |
| 100.000 | 3 | 2,4 s |
| 100.000 | 8 | 4,2 s |

O tempo cresce mais com o número de posições e de retas do que com o de pontos. Na mesma máquina, uma execução
do pwlf, com uma semente, levou 80 s nos 60 casos de 12 a 40 pontos e 68 s nos 20 casos de 60 a 250 pontos; este
crate levou 3,1 s e 7,6 s.

## O que ele não faz

- **Não prova o ótimo em qualquer lugar.** Na grade, ele é exato. Fora dela, o refinamento encontrou o ótimo
  verdadeiro em todos os 100 casos em que ele é conhecido, mas é uma busca local a partir de muitos pontos de
  partida, e pode haver dados em que não o encontre. Os mesmos dados invertidos (−x) deveriam dar o mesmo erro:
  de 174 casos aleatórios, de 8 a 207 pontos e de 2 a 6 retas, um saiu diferente, por 7 × 10⁻⁵ do erro.
- **Só mínimos quadrados:** sem pesos, sem perdas robustas, sem trechos de grau maior, sem saltos na curva, sem
  forçá-la a passar por um ponto.
- **Sem estatística:** sem erros padrão, valores-p nem intervalos para as dobras. Para isso, use o pwlf ou o
  pacote de R [segmented](https://cran.r-project.org/package=segmented).
- **Uma única variável.** Para mudanças de nível, e não de inclinação, é melhor uma biblioteca de pontos de
  mudança; para uma curva suave, um spline.
- **Cada reta tem pelo menos dois valores distintos de x**, contando os extremos, para que fique determinada.
- **Erros que diferem em menos de cerca de 10⁻¹² da soma dos quadrados de y são considerados iguais.** Um
  detalhe muito menor que o resto dos dados, como uma dobra entre pontos separados por 10⁻⁶ ao lado de outros
  separados por 1, pode passar despercebido.

## Versão mínima de Rust suportada

Rust 1.88.

## Como contribuir

Relatos de bugs, ideias e pull requests são bem-vindos. Leia primeiro o [CONTRIBUTING.md](../CONTRIBUTING.md) e
use as [Discussions](https://github.com/fernandodilland/pwlf/discussions) para perguntas.

## Licença

O [pwlf](https://github.com/fernandodilland/pwlf) é distribuído sob a [licença MIT](../LICENSE).
Copyright (c) 2026 [Fernando Dilland](https://github.com/fernandodilland).
