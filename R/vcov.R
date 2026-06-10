#' Variance of a synthetic difference-in-differences estimate
#'
#' Standard-error estimates for a fitted [synthdid_estimate()], following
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
#' [sdid_set_threads()]). Resampling indices are drawn in R, so results are
#' reproducible with [set.seed()] and match the reference implementation.
#'
#' @param object A `synthdid_estimate`.
#' @param method Variance method; one of `"bootstrap"`, `"jackknife"`,
#'   `"placebo"`, or `NULL` (the default) to choose automatically.
#' @param replications Number of replications for bootstrap and placebo.
#' @param ... Ignored.
#' @return A 1x1 variance matrix, row/column named `"att"`.
#' @references Arkhangelsky, Athey, Hirshberg, Imbens, Wager (2021).
#'   "Synthetic Difference-in-Differences."
#' @method vcov synthdid_estimate
#' @export
vcov.synthdid_estimate <- function(object, method = NULL, replications = 200, ...) {
  se <- standard_error(object, method, replications)
  matrix(se^2, dimnames = list("att", "att"))
}

#' Confidence interval for a synthetic difference-in-differences estimate
#'
#' Normal-approximation interval `coef +/- z * se`, where the standard error
#' follows [vcov.synthdid_estimate()] (including its automatic method selection
#' and warn-and-`NA` behaviour).
#'
#' @param object A `synthdid_estimate`.
#' @param parm Ignored; the single parameter is the treatment effect `"att"`.
#' @param level Confidence level.
#' @param method,replications Passed to [vcov.synthdid_estimate()].
#' @param ... Ignored.
#' @return A 1x2 matrix with the lower and upper bounds, row named `"att"`.
#' @method confint synthdid_estimate
#' @export
confint.synthdid_estimate <- function(object, parm, level = 0.95, method = NULL,
                                      replications = 200, ...) {
  est <- as.numeric(object)
  se <- sqrt(diag(vcov(object, method = method, replications = replications)))
  a <- (1 - level) / 2
  ci <- est + se * stats::qnorm(c(a, 1 - a))
  pct <- paste(format(100 * c(a, 1 - a), trim = TRUE, scientific = FALSE), "%")
  matrix(ci, nrow = 1, dimnames = list("att", pct))
}

#' Standard error of a synthetic difference-in-differences estimate
#'
#' Convenience wrapper returning the standard error (the square root of
#' [vcov.synthdid_estimate()]).
#'
#' @param ... Arguments passed to [vcov.synthdid_estimate()].
#' @return A 1x1 matrix of standard errors.
#' @export
synthdid_se <- function(...) {
  sqrt(stats::vcov(...))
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
    match.arg(method, c("bootstrap", "jackknife", "placebo"))
  }
  se <- tryCatch(
    switch(method,
      bootstrap = bootstrap_se(object, replications),
      jackknife = jackknife_se(object),
      placebo   = placebo_se(object, replications)
    ),
    error = function(e) NA_real_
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

bootstrap_se <- function(object, replications) {
  setup <- attr(object, "setup")
  N <- nrow(setup$Y)
  N0 <- setup$N0
  if (N0 == N - 1) {
    return(NA_real_)
  }
  index <- vector("list", replications)
  n0 <- integer(replications)
  count <- 0L
  while (count < replications) {
    ind <- sample.int(N, N, replace = TRUE)
    if (!(all(ind <= N0) || all(ind > N0))) {
      count <- count + 1L
      ind <- sort(ind)
      index[[count]] <- ind
      n0[count] <- sum(ind <= N0)
    }
  }
  est <- refit_batch(object, index, n0, fixed.weights = FALSE)
  sqrt((replications - 1) / replications) * stats::sd(est)
}

placebo_se <- function(object, replications) {
  setup <- attr(object, "setup")
  N <- nrow(setup$Y)
  N0 <- setup$N0
  N1 <- N - N0
  if (N0 <= N1) {
    cli::cli_abort("Placebo SE requires more control units than treated units.")
  }
  index <- replicate(replications, sample.int(N0, N0), simplify = FALSE)
  n0 <- rep(N0 - N1, replications)
  est <- refit_batch(object, index, n0, fixed.weights = FALSE)
  sqrt((replications - 1) / replications) * stats::sd(est)
}

jackknife_se <- function(object) {
  setup <- attr(object, "setup")
  weights <- attr(object, "weights")
  N <- nrow(setup$Y)
  N0 <- setup$N0
  if (N0 == N - 1 || sum(weights$omega != 0) == 1) {
    return(NA_real_)
  }
  index <- lapply(seq_len(N), function(i) seq_len(N)[-i])
  n0 <- vapply(index, function(ind) sum(ind <= N0), integer(1))
  est <- refit_batch(object, index, n0, fixed.weights = TRUE)
  sqrt(((N - 1) / N) * (N - 1) * stats::var(est))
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
