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
#' @param x A `sdid`.
#' @param ... Ignored.
#' @return A tibble with `time`, `treated`, `.fitted`, `.resid`, and `period`
#'   (`"pre"`/`"post"`).
#' @method augment sdid
#' @export
augment.sdid <- function(x, ...) {
  p <- sdid_paths(x)
  tibble::tibble(
    time = p$time,
    treated = p$treated,
    .fitted = p$synthetic,
    .resid = p$treated - p$synthetic,
    period = p$period
  )
}
