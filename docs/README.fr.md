# pwlf

[English](../README.md) · [Español](README.es.md) · [Português](README.pt-BR.md) · **Français** · [Deutsch](README.de.md) · [日本語](README.ja.md) · [简体中文](README.zh-CN.md)

[![Software License](https://img.shields.io/badge/license-MIT-brightgreen.svg?style=social)](../LICENSE)
[![crates.io version](https://img.shields.io/crates/v/pwlf?style=social&logo=rust)](https://crates.io/crates/pwlf)
[![crates.io downloads](https://img.shields.io/crates/d/pwlf?style=social&logo=rust)](https://crates.io/crates/pwlf)
[![docs.rs](https://img.shields.io/docsrs/pwlf?style=social&logo=docsdotrs)](https://docs.rs/pwlf)
[![CI](https://img.shields.io/github/actions/workflow/status/fernandodilland/pwlf/ci.yml?style=social&logo=githubactions&label=CI)](https://github.com/fernandodilland/pwlf/actions/workflows/ci.yml)

Ajuste à des données une fonction affine par morceaux et continue : quelques droites mises bout à bout, avec les
coudes là où l'erreur des moindres carrés est la plus faible. Par exemple, le point où un service ne monte plus
en charge, celui où un capteur sature, ou la température à partir de laquelle la consommation augmente.

C'est une implémentation indépendante en Rust de l'idée de
[pwlf](https://github.com/cjekel/piecewise_linear_fit_py), la bibliothèque Python de Charles Jekel. Ce n'est pas
un portage, et il n'y a aucun lien entre les deux : la méthode est différente, sans aucun hasard, et les mêmes
données donnent toujours la même courbe.

```text
levels off at 12.03 workers
  before: +948.7 requests/s per worker
  after:  -20.0 requests/s per worker
  at 40 workers, expect 10860 requests/s
lines chosen: 2
```

Ce sont les requêtes par seconde d'un service avec 1 à 32 workers, sur des données d'exemple fabriquées avec la
forme qu'a une telle mesure ([`examples/saturation.rs`](../examples/saturation.rs)).

## Utilisation

```sh
cargo add pwlf
```

```rust
let curve = pwlf::fit(&workers, &rps, 2)?;
println!("levels off at {:.2} workers", curve.breaks()[1]);
println!("slopes {:?}", curve.slopes());
println!("at 40 workers, {:.0}", curve.predict(40.0));
```

| Pour | Utilisez |
|---|---|
| La meilleure courbe de `k` droites | `pwlf::fit(&x, &y, k)` |
| Le nombre de droites aussi, selon le critère d'information bayésien | `Search::new().choose(&x, &y, max)` |
| Les moindres carrés avec les coudes que vous donnez | `pwlf::fit_with_breaks(&x, &y, &breaks)` |
| Une recherche plus fine ou plus rapide | `Search::new().between(n).max_positions(m)` |
| La meilleure courbe exacte, avec des coudes sur une grille seulement | `Search::new().refine(false)` |

Une `Curve` donne ses coudes (`breaks`), ses hauteurs (`heights`), ses pentes (`slopes`), ses ordonnées à
l'origine (`intercepts`), `predict(x)` et `ssr`, la somme des carrés des résidus. Les points peuvent arriver
dans n'importe quel ordre, avec des x répétés et des x loin de zéro, comme des temps en secondes.

## Comment il fonctionne

Une fois les coudes fixés, la courbe est un problème linéaire de moindres carrés. Le plus difficile est de
savoir où les placer.

1. **Sur une grille, exactement.** La grille est formée de chaque x distinct et de 20 positions entre deux x
   voisins, avec 1 000 positions au maximum. Une programmation dynamique trouve la courbe de moindre erreur dont
   les coudes sont sur la grille : à chaque position, elle garde la meilleure erreur en fonction de la hauteur
   de la courbe à cet endroit, qui est le minimum d'un ensemble de paraboles, et elle écarte celles qui ne
   peuvent jamais être le minimum (Maidstone, Fearnhead et Letchford, « Detecting changes in slope with an L0
   penalty », J. Computational and Graphical Statistics, 2019).
2. **N'importe où, en affinant.** Quand les autres sont fixés, on peut trouver exactement le meilleur endroit
   pour un coude : à une valeur de x, ou là où les deux droites ajustées séparément de chaque côté d'un
   intervalle se croisent à l'intérieur de celui-ci (Hudson, « Fitting segmented curves whose join points have
   to be estimated », JASA, 1966). Chaque coude, à tour de rôle, va à son meilleur endroit. Les meilleures
   courbes d'une grille plus grossière, avec chaque coude à chaque endroit où il peut être, sont affinées de la
   même façon, et la meilleure de toutes est la réponse.

Les coûts des droites viennent de sommes cumulées gardées en arithmétique double-double, pour que les longues
séries de données et les x comme 1,7 × 10⁹ ne perdent pas de chiffres. La résolution finale utilise des
rotations de Givens.

## Comment il est testé

Par rapport à des références calculées à part, gardées dans `tests/data` avec le script qui les a produites,
`references.py` :

| Par rapport à | Cas | Résultat |
|---|---|---|
| Toutes les combinaisons de positions de la grille, par force brute avec NumPy | 60 | la même erreur minimale, à moins de 10⁻⁹ près |
| Le vrai optimum avec des coudes n'importe où : toutes les structures de Hudson (1966), résolues avec NumPy | 100 | le même, à moins de 10⁻¹³ près |
| [pwlf](https://pypi.org/project/pwlf/) 2.7.0, la meilleure de cinq graines | 110 | jamais pire ; meilleur dans 13, jusqu'à 21 % |
| `numpy.linalg.lstsq` avec les coudes donnés | 40 | les mêmes hauteurs et la même erreur, à moins de 10⁻⁸ près |

On ne peut trouver le vrai optimum par force brute qu'avec peu de données : ces cas ont de 8 à 14 points et de 2
à 4 droites. Les cas de pwlf ont de 12 à 250 points et de 2 à 6 droites. Parmi eux, 40 optimums et 30 cas de
pwlf ont été faits après le choix des valeurs par défaut, avec d'autres formes de données, pour vérifier ces
valeurs. Les cinq graines de pwlf ne donnaient pas le même résultat dans 47 des 110 cas, avec des écarts allant
jusqu'à 35 %.

Avec des données aléatoires, on vérifie que l'erreur est bien celle de la courbe, que les coudes couvrent les
données, que plus de droites ne donnent jamais un moins bon ajustement, et que déplacer et étirer les données
change l'erreur comme il se doit.

## Vitesse

Sur une machine partagée à quatre cœurs, avec `--release` et les valeurs par défaut :

| Points | Droites | Temps |
|---|---|---|
| 100 | 5 | 0,21 s |
| 1 000 | 3 | 0,12 s |
| 1 000 | 8 | 0,63 s |
| 10 000 | 8 | 1,1 s |
| 100 000 | 3 | 2,4 s |
| 100 000 | 8 | 4,2 s |

Le temps augmente davantage avec le nombre de positions et de droites qu'avec le nombre de points. Sur la même
machine, une exécution de pwlf, avec une seule graine, a mis 80 s pour les 60 cas de 12 à 40 points et 68 s pour
les 20 cas de 60 à 250 points ; ce crate a mis 3,1 s et 7,6 s.

## Ce qu'il ne fait pas

- **L'optimum n'importe où n'est pas prouvé.** Sur la grille, il est exact. En dehors, l'affinage a trouvé le
  vrai optimum dans les 100 cas où on le connaît, mais c'est une recherche locale à partir de nombreux points de
  départ, et il peut y avoir des données où elle le manque. Les mêmes données inversées (−x) devraient donner la
  même erreur : sur 174 cas aléatoires, de 8 à 207 points et de 2 à 6 droites, un seul était différent, de
  7 × 10⁻⁵ de l'erreur.
- **Moindres carrés seulement :** pas de poids, pas de pertes robustes, pas de morceaux de degré supérieur, pas
  de sauts dans la courbe, pas de courbe forcée à passer par un point.
- **Pas de statistiques :** pas d'erreurs types, de valeurs p ni d'intervalles pour les coudes. Pour cela, il y
  a pwlf ou le paquet R [segmented](https://cran.r-project.org/package=segmented).
- **Une seule variable.** Pour des changements de niveau plutôt que de pente, une bibliothèque de détection de
  ruptures convient mieux ; pour une courbe lisse, une spline.
- **Chaque droite a au moins deux valeurs distinctes de x**, en comptant ses extrémités, pour être déterminée.
- **Les erreurs qui diffèrent de moins d'environ 10⁻¹² de la somme des carrés de y sont considérées comme
  égales.** Un détail bien plus petit que le reste des données, comme un coude entre des points distants de 10⁻⁶
  à côté d'autres distants de 1, peut lui échapper.

## Version minimale de Rust prise en charge

Rust 1.88.

## Contribuer

Les signalements de bugs, les idées et les pull requests sont les bienvenus. Lisez d'abord
[CONTRIBUTING.md](../CONTRIBUTING.md), et utilisez les
[Discussions](https://github.com/fernandodilland/pwlf/discussions) pour vos questions.

## Licence

[pwlf](https://github.com/fernandodilland/pwlf) est distribué sous la [licence MIT](../LICENSE).
Copyright (c) 2026 [Fernando Dilland](https://github.com/fernandodilland).
