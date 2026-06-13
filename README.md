
<!-- README.md is generated from README.Rmd. Please edit that file -->

# understudy

<!-- badges: start -->

[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![R-CMD-check](https://github.com/belian-earth/understudy/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/belian-earth/understudy/actions/workflows/R-CMD-check.yaml)
[![Codecov test
coverage](https://codecov.io/gh/belian-earth/understudy/graph/badge.svg)](https://app.codecov.io/gh/belian-earth/understudy)
<!-- badges: end -->

**understudy** fits the synthetic difference-in-differences (SDID)
estimator of Arkhangelsky et al. (2021) with the Frank-Wolfe weight
solver written in Rust (via
[extendr](https://github.com/extendr/extendr)) and an `lm()`-style
interface. Beyond the core estimator it adds:

- **staggered adoption** with cohort aggregation, and **event-study**
  dynamic effects (`event_study()`);
- **conformal inference** for the per-period counterfactual
  (`augment()`, `conformal_test()`), valid with a single treated unit;
- **two covariate-adjustment methods** (`projected`, the Kranz default,
  and `optimized`).

Point estimates are validated to match the reference implementations
exactly: the R [`synthdid`](https://github.com/synth-inference/synthdid)
package, the Stata [`sdid`](https://github.com/Daniel-Pailanir/sdid)
command, and Kranz’s [`xsynthdid`](https://github.com/skranz/xsynthdid).

## Installation

Installation compiles Rust, so a [Rust
toolchain](https://www.rust-lang.org/tools/install) (`cargo`, `rustc`)
is required. Then, from
[GitHub](https://github.com/belian-earth/understudy):

``` r
# install.packages("pak")
pak::pak("belian-earth/understudy")
```

## Example

Estimate the effect of California’s Proposition 99 on cigarette sales,
and read off a `check_model()`-style diagnostic.

``` r
library(understudy)

fit <- sdid(california_prop99, outcome = PacksPerCapita, unit = State,
            time = Year, treatment = treated)
fit
#> ── Synthetic diff-in-diff ──────────────────────────────────────────────────────
#> Call `sdid(data = california_prop99, outcome = PacksPerCapita, unit = State,
#> time = Year, treatment = treated)`
#> Estimate: -15.6
#> Treated: 1 unit × 12 post-periods
#> Controls: 38 units (effective 16.4)
#> Pre-periods: 19 (effective 2.8)
#> Top units: Nevada 0.12, New Hampshire 0.11, Connecticut 0.08 (+25 more)
#> Top periods: 1988 0.43, 1986 0.37, 1987 0.21
#> Standard errors via `summary()` or `vcov()`
```

``` r
plot(fit, type = "diagnostic")
```

<img src="man/figures/README-diagnostic-1.png" alt="" width="100%" />

The panels show the treated-vs-synthetic trajectory, the per-period
effect with a conformal band, each control’s weighted contribution, and
the unit weights. See `vignette("getting-started")`,
`vignette("inference")`, `vignette("covariates")`, and
`vignette("staggered")` for more.

## References and related work

- Arkhangelsky, Athey, Hirshberg, Imbens & Wager (2021), “Synthetic
  Difference-in-Differences,” *American Economic Review*. Reference R
  package: [synthdid](https://github.com/synth-inference/synthdid).
- Clarke, Pailanir, Athey & Imbens (2023), the Stata
  [sdid](https://github.com/Daniel-Pailanir/sdid) command (staggered
  adoption).
- Kranz (2022), covariate projection, R package
  [xsynthdid](https://github.com/skranz/xsynthdid).
- Chernozhukov, Wuthrich & Zhu (2021), conformal inference for synthetic
  controls.
- Greathouse, [mlsynth](https://github.com/jgreathouse9/mlsynth)
  (Python): the reference implementation for the spatial estimator
  (`spatial_sdid()`), and the source of the power-analysis and balance
  diagnostics.
