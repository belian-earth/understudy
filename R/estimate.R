#' Synthetic difference-in-differences estimate
#'
#' Computes the synthetic difference-in-differences (SDID) treatment-effect
#' estimate of Arkhangelsky et al. (2021). A parity-focused port of
#' `synthdid::synthdid_estimate()`; the full estimate pipeline (collapsing,
#' the two-pass Frank-Wolfe weight solve, and the final contraction) runs in
#' Rust, while argument handling and the result object are managed in R.
#'
#' The outcome matrix `Y` must be arranged with control units in the first
#' `N0` rows and treated units last, and pre-treatment periods in the first
#' `T0` columns. [panel_matrices()] produces this layout from a long panel.
#'
#' @param Y Numeric `N x T` outcome matrix (units by time).
#' @param N0 Number of control units (the first `N0` rows of `Y`).
#' @param T0 Number of pre-treatment periods (the first `T0` columns of `Y`).
#' @param X Optional `N x T x C` array of time-varying covariates. With one or
#'   more covariates the coefficients are fit jointly with the weights and the
#'   outcome is adjusted before contraction. Defaults to no covariates.
#' @param noise.level Estimate of outcome noise; defaults to the standard
#'   deviation of first differences within the pre-treatment control block.
#' @param eta.omega,eta.lambda Regularisation multipliers for the unit and time
#'   weights. Defaults follow the reference implementation.
#' @param zeta.omega,zeta.lambda Regularisation levels; default to the `eta`
#'   values scaled by `noise.level`.
#' @param omega.intercept,lambda.intercept Logical; include an intercept
#'   (column/row demeaning) when solving for the respective weights.
#' @param weights Optional list with elements `omega` and/or `lambda` to fix
#'   weights or warm-start the solve.
#' @param update.omega,update.lambda Logical; whether to solve for each weight
#'   vector. Default to solving whenever the weight is not supplied.
#' @param min.decrease Frank-Wolfe stopping tolerance.
#' @param max.iter Maximum Frank-Wolfe iterations after sparsification.
#' @param sparsify Either `NULL` to disable sparsification or the default
#'   thresholding function. Only the default behaviour is supported; a custom
#'   function is treated as the default.
#' @param max.iter.pre.sparsify Iterations for the warm-up solve.
#' @param se Optionally attach a standard error at fit time: `TRUE` to choose
#'   the method automatically (see [vcov.synthdid_estimate()]), or a method name
#'   (`"bootstrap"`, `"jackknife"`, `"placebo"`). `NULL` (default) computes no
#'   standard error. Draws use the current RNG, so set [set.seed()] for
#'   reproducibility.
#' @param se.replications Replications for the attached standard error.
#'
#' @return A scalar of class `synthdid_estimate` carrying the fitted `weights`,
#'   the `setup` data, and the solver `opts` as attributes.
#'
#' @references Arkhangelsky, Athey, Hainmueller, Imbens, Wager (2021).
#'   "Synthetic Difference-in-Differences." American Economic Review.
#' @seealso [sc_estimate()], [did_estimate()], [panel_matrices()], [vcov.synthdid_estimate()]
#' @export
#' @examples
#' setup <- panel_matrices(california_prop99)
#' synthdid_estimate(setup$Y, setup$N0, setup$T0)
synthdid_estimate <- function(Y, N0, T0,
                              X = array(dim = c(dim(Y), 0)),
                              noise.level = stats::sd(apply(Y[1:N0, 1:T0, drop = FALSE], 1, diff)),
                              eta.omega = ((nrow(Y) - N0) * (ncol(Y) - T0))^(1 / 4),
                              eta.lambda = 1e-6,
                              zeta.omega = eta.omega * noise.level,
                              zeta.lambda = eta.lambda * noise.level,
                              omega.intercept = TRUE, lambda.intercept = TRUE,
                              weights = list(omega = NULL, lambda = NULL),
                              update.omega = is.null(weights$omega),
                              update.lambda = is.null(weights$lambda),
                              min.decrease = 1e-5 * noise.level, max.iter = 1e4,
                              sparsify = sparsify_function,
                              max.iter.pre.sparsify = 100,
                              se = NULL, se.replications = 200) {
  if (!is.matrix(Y)) {
    cli::cli_abort("{.arg Y} must be a matrix.")
  }
  if (!(nrow(Y) > N0 && ncol(Y) > T0)) {
    cli::cli_abort("Need {.arg N0} < nrow(Y) and {.arg T0} < ncol(Y).")
  }
  if (!is.list(weights)) {
    cli::cli_abort("{.arg weights} must be a list with elements {.field omega} and {.field lambda}.")
  }
  if (!update.lambda && is.null(weights$lambda)) {
    cli::cli_abort("{.arg weights$lambda} must be supplied when {.code update.lambda = FALSE}.")
  }
  if (!update.omega && is.null(weights$omega)) {
    cli::cli_abort("{.arg weights$omega} must be supplied when {.code update.omega = FALSE}.")
  }
  storage.mode(Y) <- "double"
  if (length(dim(X)) == 2) {
    dim(X) <- c(dim(X), 1)
  }
  if (!(length(dim(X)) == 3 && all(dim(X)[1:2] == dim(Y)))) {
    cli::cli_abort("{.arg X} must share the first two dimensions of {.arg Y}.")
  }

  lambda.warm <- if (is.null(weights$lambda)) numeric(0) else as.double(weights$lambda)
  omega.warm <- if (is.null(weights$omega)) numeric(0) else as.double(weights$omega)

  if (dim(X)[3] == 0) {
    use.sparsify <- !is.null(sparsify)
    if (is.null(sparsify)) {
      max.iter.pre.sparsify <- max.iter
    }
    fit <- sdid_estimate_rs(
      Y, as.integer(N0), as.integer(T0),
      zeta.lambda, zeta.omega, lambda.intercept, omega.intercept,
      update.lambda, update.omega, min.decrease,
      as.integer(max.iter), as.integer(max.iter.pre.sparsify), use.sparsify,
      lambda.warm, omega.warm
    )
    out.weights <- list(
      lambda = fit$lambda,
      omega = fit$omega,
      beta = numeric(0),
      lambda.vals = if (length(fit$lambda_vals)) fit$lambda_vals else NULL,
      omega.vals = if (length(fit$omega_vals)) fit$omega_vals else NULL
    )
    out.weights$vals <- combine_vals(out.weights$lambda.vals, out.weights$omega.vals)
  } else {
    storage.mode(X) <- "double"
    fit <- sdid_estimate_cov_rs(
      Y, X, as.integer(N0), as.integer(T0),
      zeta.lambda, zeta.omega, lambda.intercept, omega.intercept,
      update.lambda, update.omega, min.decrease, as.integer(max.iter),
      lambda.warm, omega.warm
    )
    out.weights <- list(
      lambda = fit$lambda, omega = fit$omega, beta = fit$beta,
      lambda.vals = NULL, omega.vals = NULL, vals = NULL
    )
  }

  estimate <- new_synthdid_estimate(
    matrix(fit$estimate),
    estimator = "synthdid_estimate",
    weights = out.weights,
    setup = list(Y = Y, X = X, N0 = N0, T0 = T0),
    opts = list(zeta.omega = zeta.omega, zeta.lambda = zeta.lambda,
                omega.intercept = omega.intercept, lambda.intercept = lambda.intercept,
                update.omega = update.omega, update.lambda = update.lambda,
                min.decrease = min.decrease, max.iter = max.iter)
  )
  if (!isFALSE(se) && !is.null(se)) {
    attr(estimate, "inference") <- attach_inference(estimate, se, se.replications)
  }
  estimate
}

# Compute a standard error to carry with the estimate. `se` is TRUE (auto
# method) or a method name. Records the method and replications used so it can
# be reported faithfully.
attach_inference <- function(object, se, replications) {
  method <- if (isTRUE(se)) select_se_method(object) else se
  list(method = method, replications = replications,
       se = standard_error(object, method, replications))
}

#' Synthetic control estimate
#'
#' Special case of [synthdid_estimate()] that fixes the time weights to zero
#' and drops the unit intercept, recovering the synthetic control estimator.
#'
#' @inheritParams synthdid_estimate
#' @param eta.omega Regularisation multiplier for the unit weights.
#' @param ... Passed to [synthdid_estimate()].
#' @return A `synthdid_estimate` object.
#' @export
sc_estimate <- function(Y, N0, T0, eta.omega = 1e-6, ...) {
  estimate <- synthdid_estimate(Y, N0, T0, eta.omega = eta.omega,
                                weights = list(lambda = rep(0, T0)),
                                omega.intercept = FALSE, ...)
  attr(estimate, "estimator") <- "sc_estimate"
  estimate
}

#' Difference-in-differences estimate
#'
#' Special case of [synthdid_estimate()] that fixes uniform unit and time
#' weights, recovering the classical difference-in-differences estimator.
#'
#' @inheritParams synthdid_estimate
#' @param ... Passed to [synthdid_estimate()].
#' @return A `synthdid_estimate` object.
#' @export
did_estimate <- function(Y, N0, T0, ...) {
  estimate <- synthdid_estimate(Y, N0, T0,
                                weights = list(lambda = rep(1 / T0, T0), omega = rep(1 / N0, N0)), ...)
  attr(estimate, "estimator") <- "did_estimate"
  estimate
}

# --- internal helpers -------------------------------------------------------

new_synthdid_estimate <- function(estimate, estimator, weights, setup, opts) {
  class(estimate) <- "synthdid_estimate"
  attr(estimate, "estimator") <- estimator
  attr(estimate, "weights") <- weights
  attr(estimate, "setup") <- setup
  attr(estimate, "opts") <- opts
  estimate
}

# Combine the lambda and omega objective trajectories into a single decreasing
# series for diagnostics, tolerating different lengths and NULLs.
combine_vals <- function(lambda.vals, omega.vals) {
  if (is.null(lambda.vals)) return(omega.vals)
  if (is.null(omega.vals)) return(lambda.vals)
  pairwise_sum_decreasing(lambda.vals, omega.vals)
}

# Component-wise sum of two decreasing trajectories, treating trailing NA as
# "stopped decreasing" (use the last non-NA value). Port of synthdid's
# `pairwise.sum.decreasing`; pads the shorter trajectory with NA first.
pairwise_sum_decreasing <- function(x, y) {
  n <- max(length(x), length(y))
  length(x) <- n
  length(y) <- n
  na.x <- is.na(x)
  na.y <- is.na(y)
  x[na.x] <- min(x[!na.x])
  y[na.y] <- min(y[!na.y])
  out <- x + y
  out[na.x & na.y] <- NA
  out
}
