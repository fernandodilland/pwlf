# Changelog

All notable changes to this project are documented here. The format is based on
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres
to [Semantic Versioning](https://semver.org/).

## [Unreleased]

## [1.0.0] - 2026-12-30

First release.

### Added

- `fit`, the best continuous curve of a given number of lines.
- `fit_with_breaks`, least squares with the breakpoints given.
- `Search`, to set the grid of positions, refine or not, and `choose` the number of lines
  by the Bayesian information criterion.
- `Curve`, with its breakpoints, heights, slopes, intercepts, `predict` and error.

[Unreleased]: https://github.com/fernandodilland/pwlf/compare/v1.0.0...HEAD
[1.0.0]: https://github.com/fernandodilland/pwlf/releases/tag/v1.0.0
