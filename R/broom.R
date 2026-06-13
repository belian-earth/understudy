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
#' One-row tibble of design facts and fit diagnostics: the estimator,
#' treated/control and pre/post counts, number of covariates, the effective
#' (weight-concentration adjusted) sample sizes, and, for a single-block fit,
#' goodness-of-fit and relative-effect measures - the pre-treatment RMSE and
#' R-squared (how well the synthetic control tracks before treatment), the
#' lag-1 autocorrelation of the pre-period gap (`rho.pre`, a serial-correlation
#' flag for the inference assumptions), and the ATT as a percentage of the mean
#' post-period counterfactual.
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
  p <- sdid_paths(x)
  gap <- p$treated - p$synthetic
  pre <- p$period == "pre"
  post <- p$period == "post"
  obs_pre <- p$treated[pre]
  sst <- sum((obs_pre - mean(obs_pre))^2)
  cf_post_mean <- mean(p$synthetic[post])
  tibble::tibble(
    estimator = attr(x, "estimator"),
    n.treated = nrow(setup$Y) - setup$N0,
    n.control = setup$N0,
    n.pre = setup$T0,
    n.post = ncol(setup$Y) - setup$T0,
    n.covariates = dim(setup$X)[3],
    n0.effective = 1 / sum(w$omega^2),
    t0.effective = 1 / sum(w$lambda^2),
    rmse.pre = sqrt(mean(gap[pre]^2)),
    r.squared.pre = if (sst > 0) 1 - sum(gap[pre]^2) / sst else NA_real_,
    rho.pre = ar1_coef(gap[pre]),
    att.percent = if (cf_post_mean != 0) 100 * as.numeric(x) / cf_post_mean else NA_real_
  )
}

#' Augment with treated and synthetic-control trajectories
#'
#' Composes [predict.sdid()] and [residuals.sdid()]
#' into a per-period tibble: the observed treated average, the synthetic-control
#' counterfactual (`.fitted`), their gap (`.resid`), and the gap as a percent of
#' the counterfactual (`.percent`). This is the series the trajectory plot draws.
#'
#' With `conf.int = TRUE`, per-period conformal intervals are added
#' (Chernozhukov, Wuthrich & Zhu 2021): a permutation test on the counterfactual
#' residuals, valid for a single treated unit and covariate-friendly, adding
#' `.conf.low`, `.conf.high`, and a per-period `.p.value` for the null of no
#' effect. The `score` sets two independent axes: studentizing (a `"normalized"`
#' prefix widens the band per period where the controls are harder to predict)
#' and shape (a `"signed"` component gives asymmetric tails). So `"normalized"`
#' (default), `"absolute"` (constant symmetric), `"signed"` (constant
#' asymmetric), and `"normalized-signed"` (per-period asymmetric) span the
#' combinations. For dynamic effects across adoption cohorts, see
#' [event_study()].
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
#' @param score Conformal conformity score: `"normalized"` (default, per-period
#'   scaled width), `"absolute"` (symmetric constant width), `"signed"`
#'   (asymmetric), or `"normalized-signed"` (per-period scaled and asymmetric).
#' @param target One of `"effect"` (interval on `.resid`) or `"counterfactual"`
#'   (interval on `.fitted`).
#' @param diagnostics Logical; also run [conformal_diagnostics()] and attach it
#'   as the `"calibration"` attribute.
#' @param ... Ignored.
#' @return A tibble with `time`, `treated`, `.fitted`, `.resid`, `.percent`,
#'   `period` (`"pre"`/`"post"`), and, when `conf.int = TRUE`, `.conf.low`, `.conf.high`,
#'   and `.p.value`, plus a `"conformal"` attribute (achieved level, support,
#'   calibration sensitivity).
#' @method augment sdid
#' @export
augment.sdid <- function(x, conf.int = FALSE, conf.level = 0.95,
                         score = c("normalized", "absolute", "signed",
                                   "normalized-signed"),
                         target = c("effect", "counterfactual"),
                         diagnostics = FALSE, ...) {
  score <- rlang::arg_match(score)
  target <- rlang::arg_match(target)
  p <- sdid_paths(x, "augment")
  out <- tibble::tibble(
    time = p$time,
    treated = p$treated,
    .fitted = p$synthetic,
    .resid = p$treated - p$synthetic,
    .percent = ifelse(p$synthetic != 0,
                      100 * (p$treated - p$synthetic) / p$synthetic, NA_real_),
    period = p$period
  )
  if (!conf.int) {
    return(out)
  }

  band <- conformal_band(x, conf.level, score, target)
  out$.conf.low <- band$lower
  out$.conf.high <- band$upper
  out$.p.value <- band$p.value
  attr(out, "conformal") <- band$info
  if (diagnostics) {
    attr(out, "calibration") <- conformal_diagnostics(x, conf.level, score)
  }
  out
}
