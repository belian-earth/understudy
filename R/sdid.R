#' Synthetic difference-in-differences
#'
#' Fit the synthetic difference-in-differences estimator of Arkhangelsky et al.
#' (2021), or its synthetic-control / difference-in-differences special cases.
#' `sdid()` is a family verb (like [stats::glm()]): the `method` argument selects
#' the variant, and the method dispatches on what you pass as `data`:
#'
#' \itemize{
#'   \item a long, balanced **data frame** (one row per unit-time), with columns
#'     referred to lazily by bare name, string, or position;
#'   \item an [sdid_panel] object from [panel_matrices()];
#'   \item an `N x T` outcome **matrix** plus `N0`/`T0` (controls first and
#'     treated last; pre-periods first).
#' }
#'
#' @param data A data frame, an [sdid_panel], or an `N x T` outcome matrix.
#' @param outcome,unit,time,treatment Data-frame column references (bare name,
#'   string, or position). Default to columns 3, 1, 2, 4.
#' @param covariates Optional time-varying covariates (data-frame method): a
#'   vector of bare names or of strings, all of one kind.
#' @param cluster Optional grouping for clustered standard errors: a time-
#'   invariant column reference (data-frame method) or a length-`N` vector
#'   (matrix method). Bootstrap and jackknife then resample whole clusters
#'   rather than individual units. Defaults to one cluster per unit.
#' @param N0,T0 Matrix method: number of control units and pre-treatment periods.
#' @param X Matrix method: optional `N x T x C` covariate array (or a single
#'   covariate as a matrix).
#' @param method Estimator variant: `"sdid"` (default), `"sc"` (synthetic
#'   control), or `"did"` (difference-in-differences).
#' @param se Optionally attach a standard error at fit time: `TRUE` to choose the
#'   method automatically, or a method name (`"bootstrap"`, `"jackknife"`,
#'   `"placebo"`). Uses the current RNG; set [set.seed()] for reproducibility.
#' @param cov_method How covariates are adjusted for (when `covariates`/`X` are
#'   given). `"projected"` (this package's default; Kranz 2022, the `"projected"`
#'   option in Stata `sdid`) estimates the covariate coefficients from a two-way
#'   fixed-effects regression over the not-yet-treated observations and
#'   residualises before fitting. `"optimized"` (Arkhangelsky et al. 2021,
#'   matching the R `synthdid` package and the Stata `sdid` default) solves them
#'   jointly inside the covariate solver. We default to projected because it is
#'   more robust to high-variance covariates and keeps conformal inference valid
#'   with covariates; use optimized for parity with R `synthdid`. Two caveats on
#'   the non-default optimized method: it can be sensitive to covariates on very
#'   different scales (standardise them, or prefer projected), and, for block
#'   designs, resampling standard errors re-estimate its coefficients each
#'   replication. For staggered designs the resampling standard error holds the
#'   per-cohort coefficients fixed, as it does the unit and time weights, and
#'   residualises each cohort by them so the variance is computed on the same
#'   covariate-adjusted outcome as the point estimate. For projected, resampling
#'   standard errors hold the coefficients fixed (treating the adjustment as
#'   known), which can be mildly anti-conservative in small panels; conformal
#'   intervals (see [augment.sdid()]) avoid this entirely.
#' @param ... Advanced solver controls passed on (e.g. `zeta.omega`, `max.iter`,
#'   `weights`); these override the `method` preset.
#'
#' @return An object of class `sdid`: the estimate, with the fitted `weights`,
#'   `setup`, `opts`, and `call` as attributes. Works with [coef()], [vcov()],
#'   [confint()], [predict()], [summary()], [plot()], and broom's [tidy()].
#'
#' @references Arkhangelsky, Athey, Hainmueller, Imbens, Wager (2021).
#'   "Synthetic Difference-in-Differences." American Economic Review.
#' @seealso [panel_matrices()], [vcov.sdid()], [tidy.sdid()]
#' @export
#' @examples
#' sdid(california_prop99, outcome = PacksPerCapita, unit = State,
#'      time = Year, treatment = treated)
#' # synthetic control / DiD variants:
#' sdid(california_prop99, method = "sc")
#' # pipe from a panel object:
#' california_prop99 |> panel_matrices() |> sdid()
sdid <- function(data, ...) {
  UseMethod("sdid")
}

#' @rdname sdid
#' @export
sdid.data.frame <- function(data, outcome = 3, unit = 1, time = 2, treatment = 4,
                            covariates = NULL, cluster = NULL,
                            method = c("sdid", "sc", "did"), se = NULL,
                            cov_method = c("projected", "optimized"), ...) {
  method <- rlang::arg_match(method)
  cov_method <- rlang::arg_match(cov_method)
  cl <- match.call()
  cl[[1L]] <- quote(sdid)
  panel <- panel_matrices(
    data,
    unit = {{ unit }}, time = {{ time }}, outcome = {{ outcome }},
    treatment = {{ treatment }}, covariates = {{ covariates }}, cluster = {{ cluster }}
  )
  fit_panel(panel, method, se, cl, cov_method = cov_method, ...)
}

#' @rdname sdid
#' @export
sdid.sdid_panel <- function(data, method = c("sdid", "sc", "did"), se = NULL,
                            cov_method = c("projected", "optimized"), ...) {
  method <- rlang::arg_match(method)
  cov_method <- rlang::arg_match(cov_method)
  cl <- match.call()
  cl[[1L]] <- quote(sdid)
  fit_panel(data, method, se, cl, cov_method = cov_method, ...)
}

#' @rdname sdid
#' @export
sdid.matrix <- function(data, N0, T0, X = NULL, cluster = NULL,
                        method = c("sdid", "sc", "did"), se = NULL,
                        cov_method = c("projected", "optimized"), ...) {
  method <- rlang::arg_match(method)
  cov_method <- rlang::arg_match(cov_method)
  if (is.null(X)) {
    X <- array(dim = c(dim(data), 0))
  }
  cl <- match.call()
  cl[[1L]] <- quote(sdid)
  run_sdid(data, N0, T0, X, method, se, cl, cluster = cluster,
           cov_method = cov_method, ...)
}

#' @rdname sdid
#' @export
sdid.default <- function(data, ...) {
  cli::cli_abort(c(
    "Don't know how to fit {.fn sdid} on {.cls {class(data)[1]}}.",
    "i" = "Supply a data frame, an {.cls sdid_panel}, or an N x T matrix with {.arg N0}/{.arg T0}."
  ))
}

# Route a panel to the block or staggered estimator.
fit_panel <- function(panel, method, se, call, ...) {
  if (isTRUE(panel$staggered)) {
    run_staggered(panel, method, se, call, ...)
  } else {
    run_sdid(panel$Y, panel$N0, panel$T0, panel$X, method, se, call,
             cluster = panel$cluster, ...)
  }
}

# Apply the method preset (overridden by user `...`) and run the engine.
# The captured `call` is attached afterwards, not spliced into the call, so the
# language object is never evaluated (which would re-enter sdid()).
run_sdid <- function(Y, N0, T0, X, method, se, call, cluster = NULL, ...) {
  args <- utils::modifyList(method_preset(method, N0, T0), list(...))
  est <- rlang::exec(
    sdid_fit, Y = Y, N0 = N0, T0 = T0, X = X, cluster = cluster,
    se = se, estimator = method, !!!args
  )
  attr(est, "call") <- call
  est
}
