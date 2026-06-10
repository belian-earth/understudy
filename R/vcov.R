#' Variance of a synthetic difference-in-differences estimate
#'
#' Standard-error estimates for a fitted [sdid()], following
#' Arkhangelsky et al. (2021):
#' \itemize{
#'   \item `"bootstrap"` (Algorithm 2): resample units with replacement.
#'   \item `"jackknife"` (Algorithm 3): fixed-weights leave-one-unit-out.
#'   \item `"placebo"` (Algorithm 4): treat random controls as placebo-treated;
#'     the only option valid with a single treated unit.
#' }
#'
#' By default (`method = NULL`) the method is selected automatically for the
#' design: `"placebo"` when there is a single treated unit, otherwise
#' `"bootstrap"`. If the selected (or requested) method is undefined for the
#' design - for example bootstrap or jackknife with one treated unit, or placebo
#' with no more controls than treated units - the result is `NA` accompanied by
#' an informative warning naming a method that would work; it never errors.
#'
#' Bootstrap and placebo replications are refit in parallel via Rust/rayon (see
#' [sdid_threads()]). Resampling indices are drawn in R, so results are
#' reproducible with [set.seed()] and match the reference implementation.
#'
#' If the fit carries a `cluster` (set via [sdid()] or [panel_matrices()]),
#' `"bootstrap"` and `"jackknife"` resample whole clusters rather than units;
#' the jackknife is then a delete-one-cluster jackknife over the cluster count.
#' Clustered `"placebo"` is not yet implemented and falls back to the unit-level
#' placebo with a warning.
#'
#' @param object A `sdid`.
#' @param method Variance method; one of `"bootstrap"`, `"jackknife"`,
#'   `"placebo"`, or `NULL` (the default) to choose automatically.
#' @param replications Number of replications for bootstrap and placebo.
#' @param ... Ignored.
#' @return A 1x1 variance matrix, row/column named `"att"`.
#' @references Arkhangelsky, Athey, Hirshberg, Imbens, Wager (2021).
#'   "Synthetic Difference-in-Differences."
#' @method vcov sdid
#' @export
vcov.sdid <- function(object, method = NULL, replications = 200, ...) {
  se <- if (isTRUE(attr(object, "staggered"))) {
    staggered_se(object, method, replications)
  } else {
    standard_error(object, method, replications)
  }
  matrix(se^2, dimnames = list("att", "att"))
}

#' Confidence interval for a synthetic difference-in-differences estimate
#'
#' Normal-approximation interval `coef +/- z * se`, where the standard error
#' follows [vcov.sdid()] (including its automatic method selection
#' and warn-and-`NA` behaviour).
#'
#' @param object A `sdid`.
#' @param parm Ignored; the single parameter is the treatment effect `"att"`.
#' @param level Confidence level.
#' @param method,replications Passed to [vcov.sdid()].
#' @param ... Ignored.
#' @return A 1x2 matrix with the lower and upper bounds, row named `"att"`.
#' @method confint sdid
#' @export
confint.sdid <- function(object, parm, level = 0.95, method = NULL,
                                      replications = 200, ...) {
  est <- as.numeric(object)
  se <- sqrt(diag(vcov(object, method = method, replications = replications)))
  a <- (1 - level) / 2
  ci <- est + se * stats::qnorm(c(a, 1 - a))
  pct <- paste(format(100 * c(a, 1 - a), trim = TRUE, scientific = FALSE), "%")
  matrix(ci, nrow = 1, dimnames = list("att", pct))
}

# --- method selection + graceful NA ----------------------------------------

# Auto-select the variance method appropriate to the design.
select_se_method <- function(object) {
  setup <- attr(object, "setup")
  if (nrow(setup$Y) - setup$N0 == 1) "placebo" else "bootstrap"
}

# Compute the standard error for `method` (auto if NULL); on an undefined
# design return NA with an informative warning rather than erroring.
standard_error <- function(object, method, replications) {
  method <- if (is.null(method)) {
    select_se_method(object)
  } else {
    rlang::arg_match(method, c("bootstrap", "jackknife", "placebo"))
  }
  se <- rlang::try_fetch(
    switch(method,
      bootstrap = bootstrap_se(object, replications),
      jackknife = jackknife_se(object),
      placebo   = placebo_se(object, replications)
    ),
    error = function(cnd) NA_real_
  )
  if (is.na(se)) {
    setup <- attr(object, "setup")
    N1 <- nrow(setup$Y) - setup$N0
    hint <- if (method %in% c("bootstrap", "jackknife")) {
      "Needs more than one treated unit; try {.code method = \"placebo\"}."
    } else {
      "Placebo needs more control units than treated units."
    }
    cli::cli_warn(c(
      "The {.val {method}} standard error is undefined for this design (N1 = {N1}); returning NA.",
      "i" = hint
    ))
  }
  se
}

# --- per-method drivers -----------------------------------------------------

# Resampling units for bootstrap/jackknife: a list of 1-based row-index vectors,
# one per cluster, in a stable order. With no cluster set, each unit is its own
# singleton cluster, which makes cluster resampling RNG-identical to unit-level
# resampling (preserving reference parity).
cluster_groups <- function(object) {
  setup <- attr(object, "setup")
  N <- nrow(setup$Y)
  cl <- setup$cluster
  if (is.null(cl)) {
    return(as.list(seq_len(N)))
  }
  unname(split(seq_len(N), cl))
}

# Resample index sets for each method, returned as
# list(index = <list of 1-based row vectors>, n0 = <int>, fixed.weights = <lgl>),
# or NULL when the method is undefined for the design. Drawing indices here (not
# inside the SE aggregation) lets the scalar and pointwise paths consume the
# identical RNG draw, so set.seed parity is preserved across both.
bootstrap_index <- function(object, replications) {
  setup <- attr(object, "setup")
  N <- nrow(setup$Y)
  N0 <- setup$N0
  if (N0 == N - 1) {
    return(NULL)
  }
  groups <- cluster_groups(object)
  G <- length(groups)
  index <- vector("list", replications)
  n0 <- integer(replications)
  count <- 0L
  while (count < replications) {
    ind <- unlist(groups[sample.int(G, G, replace = TRUE)])
    if (!(all(ind <= N0) || all(ind > N0))) {
      count <- count + 1L
      ind <- sort(ind)
      index[[count]] <- ind
      n0[count] <- sum(ind <= N0)
    }
  }
  list(index = index, n0 = n0, fixed.weights = FALSE)
}

placebo_index <- function(object, replications) {
  setup <- attr(object, "setup")
  N <- nrow(setup$Y)
  N0 <- setup$N0
  N1 <- N - N0
  if (N0 <= N1) {
    cli::cli_abort("Placebo SE requires more control units than treated units.")
  }
  if (!is.null(setup$cluster) && length(unique(setup$cluster)) < N) {
    cli::cli_warn(c(
      "Clustered placebo standard errors are not yet implemented.",
      "i" = "Reporting the unit-level placebo SE; for clustered inference use \\
             {.code method = \"bootstrap\"} or {.code \"jackknife\"}."
    ))
  }
  index <- replicate(replications, sample.int(N0, N0), simplify = FALSE)
  n0 <- rep(N0 - N1, replications)
  list(index = index, n0 = n0, fixed.weights = FALSE)
}

jackknife_index <- function(object) {
  setup <- attr(object, "setup")
  weights <- attr(object, "weights")
  N <- nrow(setup$Y)
  N0 <- setup$N0
  if (N0 == N - 1 || sum(weights$omega != 0) == 1) {
    return(NULL)
  }
  groups <- cluster_groups(object)
  G <- length(groups)
  if (G < 2) {
    return(NULL)
  }
  index <- lapply(seq_len(G), function(g) sort(unlist(groups[-g])))
  n0 <- vapply(index, function(ind) sum(ind <= N0), integer(1))
  list(index = index, n0 = n0, fixed.weights = TRUE)
}

bootstrap_se <- function(object, replications) {
  d <- bootstrap_index(object, replications)
  if (is.null(d)) {
    return(NA_real_)
  }
  est <- refit_batch(object, d$index, d$n0, d$fixed.weights)
  sqrt((replications - 1) / replications) * stats::sd(est)
}

placebo_se <- function(object, replications) {
  d <- placebo_index(object, replications)
  est <- refit_batch(object, d$index, d$n0, d$fixed.weights)
  sqrt((replications - 1) / replications) * stats::sd(est)
}

jackknife_se <- function(object) {
  d <- jackknife_index(object)
  if (is.null(d)) {
    return(NA_real_)
  }
  est <- refit_batch(object, d$index, d$n0, d$fixed.weights)
  G <- length(d$index)
  sqrt(((G - 1) / G) * (G - 1) * stats::var(est))
}

# Refit a batch of resampled index sets through the Rust driver. `index` is a
# list of 1-based row-index vectors; `n0` the per-replication control count.
# With `fixed.weights = TRUE` the fitted weights are held fixed (jackknife),
# otherwise weights are re-solved warm-started (bootstrap, placebo).
refit_batch <- function(object, index, n0, fixed.weights) {
  setup <- attr(object, "setup")
  opts <- attr(object, "opts")
  weights <- attr(object, "weights")

  update.lambda <- if (fixed.weights) FALSE else isTRUE(opts$update.lambda)
  update.omega <- if (fixed.weights) FALSE else isTRUE(opts$update.omega)

  Y <- setup$Y
  storage.mode(Y) <- "double"
  idx <- lapply(index, function(v) as.integer(v - 1L))

  if (dim(setup$X)[3] > 0) {
    # Covariate path: lambda/omega may be fixed (jackknife) but beta is re-solved.
    X <- setup$X
    storage.mode(X) <- "double"
    vcov_estimates_cov_rs(
      Y, X, as.integer(setup$T0),
      as.double(weights$lambda), as.double(weights$omega),
      idx, as.integer(n0),
      opts$zeta.lambda, opts$zeta.omega, opts$lambda.intercept, opts$omega.intercept,
      update.lambda, update.omega, opts$min.decrease, as.integer(opts$max.iter)
    )
  } else {
    use.sparsify <- !fixed.weights
    max.iter.pre <- if (fixed.weights) opts$max.iter else 100
    vcov_estimates_rs(
      Y, as.integer(setup$T0),
      as.double(weights$lambda), as.double(weights$omega),
      idx, as.integer(n0),
      opts$zeta.lambda, opts$zeta.omega, opts$lambda.intercept, opts$omega.intercept,
      update.lambda, update.omega, opts$min.decrease,
      as.integer(opts$max.iter), as.integer(max.iter.pre), use.sparsify
    )
  }
}

# Like refit_batch, but returns the per-period treated and synthetic-control
# trajectories for each resample (reps x T matrices) rather than a scalar per
# replication. Used for pointwise uncertainty. No-covariate path only.
refit_paths <- function(object, index, n0, fixed.weights) {
  setup <- attr(object, "setup")
  if (dim(setup$X)[3] > 0) {
    cli::cli_abort(c(
      "Pointwise confidence intervals are not yet supported for fits with covariates.",
      "i" = "Use {.code conf.int = FALSE}, or refit without covariates."
    ))
  }
  opts <- attr(object, "opts")
  weights <- attr(object, "weights")
  update.lambda <- if (fixed.weights) FALSE else isTRUE(opts$update.lambda)
  update.omega <- if (fixed.weights) FALSE else isTRUE(opts$update.omega)

  Y <- setup$Y
  storage.mode(Y) <- "double"
  idx <- lapply(index, function(v) as.integer(v - 1L))
  use.sparsify <- !fixed.weights
  max.iter.pre <- if (fixed.weights) opts$max.iter else 100
  res <- vcov_paths_rs(
    Y, as.integer(setup$T0),
    as.double(weights$lambda), as.double(weights$omega),
    idx, as.integer(n0),
    opts$zeta.lambda, opts$zeta.omega, opts$lambda.intercept, opts$omega.intercept,
    update.lambda, update.omega, opts$min.decrease,
    as.integer(opts$max.iter), as.integer(max.iter.pre), use.sparsify
  )
  reps <- length(index)
  list(
    treated = matrix(res$treated, nrow = reps, ncol = res$t, byrow = TRUE),
    synthetic = matrix(res$synthetic, nrow = reps, ncol = res$t, byrow = TRUE)
  )
}

# Pointwise (per-period) standard error of either the treatment effect
# (`target = "effect"`, the observed-minus-counterfactual gap) or the synthetic
# counterfactual level (`target = "counterfactual"`), via the same resampling as
# the scalar SE. Returns a length-T vector (NA for an undefined design, with a
# warning). These bands are pointwise, not simultaneous.
pointwise_se <- function(object, method, replications, target) {
  method <- if (is.null(method)) {
    select_se_method(object)
  } else {
    rlang::arg_match(method, c("bootstrap", "jackknife", "placebo"))
  }
  d <- switch(method,
    bootstrap = bootstrap_index(object, replications),
    jackknife = jackknife_index(object),
    placebo   = placebo_index(object, replications)
  )
  T <- ncol(attr(object, "setup")$Y)
  if (is.null(d)) {
    cli::cli_warn(
      "The {.val {method}} pointwise standard error is undefined for this design; returning NA."
    )
    return(rep(NA_real_, T))
  }
  paths <- refit_paths(object, d$index, d$n0, d$fixed.weights)
  mat <- if (target == "effect") paths$treated - paths$synthetic else paths$synthetic
  if (method == "jackknife") {
    G <- nrow(mat)
    apply(mat, 2, function(col) sqrt(((G - 1) / G) * (G - 1) * stats::var(col)))
  } else {
    R <- nrow(mat)
    apply(mat, 2, function(col) sqrt((R - 1) / R) * stats::sd(col))
  }
}
