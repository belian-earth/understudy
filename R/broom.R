#' @importFrom generics tidy
#' @export
generics::tidy

#' @importFrom generics glance
#' @export
generics::glance

#' @importFrom generics augment
#' @export
generics::augment

#' Tidy a synthdid estimate
#'
#' Returns a one-row tibble in the broom convention. A standard error (and,
#' with `conf.int = TRUE`, a confidence interval) is added when requested, when
#' a `method` is given, or when the estimate already carries inference attached
#' at fit time via `se =`.
#'
#' @param x A `sdid`.
#' @param conf.int Logical; add `conf.low`/`conf.high`.
#' @param conf.level Confidence level for the interval.
#' @param method,replications Passed to [vcov.sdid()] when a
#'   standard error is computed.
#' @param ... Ignored.
#' @return A tibble with `term`, `estimate`, and optionally `std.error`,
#'   `conf.low`, `conf.high`.
#' @method tidy sdid
#' @export
tidy.sdid <- function(x, conf.int = FALSE, conf.level = 0.95,
                                   method = NULL, replications = 200, ...) {
  est <- as.numeric(x)
  inf <- attr(x, "inference")
  se <- if (!is.null(method) || conf.int) {
    sqrt(diag(vcov(x, method = method, replications = replications)))
  } else if (!is.null(inf)) {
    inf$se
  } else {
    NULL
  }
  out <- tibble::tibble(term = "att", estimate = est)
  if (!is.null(se)) {
    out$std.error <- se
    if (conf.int) {
      z <- stats::qnorm((1 + conf.level) / 2)
      out$conf.low <- est - z * se
      out$conf.high <- est + z * se
    }
  }
  out
}

#' Glance at a synthdid estimate
#'
#' One-row tibble of design facts: the estimator, treated/control and
#' pre/post counts, number of covariates, and the effective
#' (weight-concentration adjusted) sample sizes.
#'
#' @param x A `sdid`.
#' @param ... Ignored.
#' @return A one-row tibble.
#' @method glance sdid
#' @export
glance.sdid <- function(x, ...) {
  setup <- attr(x, "setup")
  if (isTRUE(attr(x, "staggered"))) {
    tab <- staggered_table(x)
    return(tibble::tibble(
      estimator = attr(x, "estimator"),
      staggered = TRUE,
      n.cohorts = nrow(tab),
      n.treated = sum(tab$n_treated),
      n.control = setup$N0,
      n.periods = ncol(setup$Y),
      n.covariates = dim(setup$X)[3]
    ))
  }
  w <- attr(x, "weights")
  tibble::tibble(
    estimator = attr(x, "estimator"),
    n.treated = nrow(setup$Y) - setup$N0,
    n.control = setup$N0,
    n.pre = setup$T0,
    n.post = ncol(setup$Y) - setup$T0,
    n.covariates = dim(setup$X)[3],
    n0.effective = 1 / sum(w$omega^2),
    t0.effective = 1 / sum(w$lambda^2)
  )
}

#' Augment with treated and synthetic-control trajectories
#'
#' Composes [predict.sdid()] and [residuals.sdid()]
#' into a per-period tibble: the observed treated average, the synthetic-control
#' counterfactual (`.fitted`), and their gap (`.resid`). This is the series the
#' trajectory plot draws.
#'
#' With `conf.int = TRUE`, per-period uncertainty is added. The default
#' `method = "conformal"` inverts a permutation test on the counterfactual
#' residuals (Chernozhukov, Wuthrich & Zhu 2021): it is valid for a single
#' treated unit, works with covariates, and adds `.conf.low`, `.conf.high`, and
#' a per-period `.p.value` for the null of no effect. The `score` sets two
#' independent axes: studentizing (a `"normalized"` prefix widens the band per
#' period where the controls are harder to predict) and shape (a `"signed"`
#' component gives asymmetric tails). So `"normalized"` (default), `"absolute"`
#' (constant symmetric), `"signed"` (constant asymmetric), and
#' `"normalized-signed"` (per-period asymmetric) span the combinations. The
#' resampling methods (`"bootstrap"`,
#' `"jackknife"`, `"placebo"`) instead take the per-period standard deviation
#' across resamples and add `.se`; these suit many-treated / event-study designs
#' and are not available with covariates.
#'
#' `target` selects what the interval describes: the treatment effect
#' (`"effect"`, default, bracketing `.resid`) or the counterfactual level
#' (`"counterfactual"`, bracketing `.fitted`). All bands are *pointwise*, not
#' simultaneous. Conformal validity rests on residual exchangeability;
#' `diagnostics = TRUE` (or [conformal_diagnostics()]) checks it empirically.
#'
#' @param x A `sdid`.
#' @param conf.int Logical; add per-period uncertainty columns.
#' @param conf.level Confidence level for the interval.
#' @param method Uncertainty method: `"conformal"` (default), `"bootstrap"`,
#'   `"jackknife"`, or `"placebo"`.
#' @param score Conformal conformity score: `"normalized"` (default, per-period
#'   scaled width), `"absolute"` (symmetric constant width), `"signed"`
#'   (asymmetric), or `"normalized-signed"` (per-period scaled and asymmetric).
#'   Ignored by the resampling methods.
#' @param replications Resampling replications (resampling methods only).
#' @param target One of `"effect"` (interval on `.resid`) or `"counterfactual"`
#'   (interval on `.fitted`).
#' @param diagnostics Logical; for `method = "conformal"`, also run
#'   [conformal_diagnostics()] and attach it as the `"calibration"` attribute.
#' @param ... Ignored.
#' @return A tibble with `time`, `treated`, `.fitted`, `.resid`, `period`
#'   (`"pre"`/`"post"`), and, when `conf.int = TRUE`, `.conf.low`/`.conf.high`
#'   plus `.p.value` (conformal) or `.se` (resampling). Conformal results carry a
#'   `"conformal"` attribute (achieved level, support, calibration sensitivity).
#' @method augment sdid
#' @export
augment.sdid <- function(x, conf.int = FALSE, conf.level = 0.95,
                         method = c("conformal", "bootstrap", "jackknife", "placebo"),
                         score = c("normalized", "absolute", "signed",
                                   "normalized-signed"),
                         replications = 200,
                         target = c("effect", "counterfactual"),
                         diagnostics = FALSE, ...) {
  method <- rlang::arg_match(method)
  score <- rlang::arg_match(score)
  target <- rlang::arg_match(target)
  p <- sdid_paths(x)
  out <- tibble::tibble(
    time = p$time,
    treated = p$treated,
    .fitted = p$synthetic,
    .resid = p$treated - p$synthetic,
    period = p$period
  )
  if (!conf.int) {
    return(out)
  }

  if (method == "conformal") {
    band <- conformal_band(x, conf.level, score, target)
    out$.conf.low <- band$lower
    out$.conf.high <- band$upper
    out$.p.value <- band$p.value
    attr(out, "conformal") <- band$info
    if (diagnostics) {
      attr(out, "calibration") <- conformal_diagnostics(x, conf.level, score)
    }
  } else {
    se <- pointwise_se(x, method, replications, target)
    z <- stats::qnorm((1 + conf.level) / 2)
    center <- if (target == "effect") out$.resid else out$.fitted
    out$.se <- se
    out$.conf.low <- center - z * se
    out$.conf.high <- center + z * se
  }
  out
}
