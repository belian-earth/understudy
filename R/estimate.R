# Internal estimation engine. The user-facing verb is the sdid() generic
# (R/sdid.R); this does the work: validate, run the Rust solver (collapsing,
# the two-pass Frank-Wolfe solve, the contraction), and assemble the `sdid`
# object. Faithful to the maths of Arkhangelsky et al. (2021).
sdid_fit <- function(Y, N0, T0,
                     X = array(dim = c(dim(Y), 0)),
                     noise.level = default_noise(Y, N0, T0),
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
                     se = NULL, se.replications = 200,
                     cluster = NULL, cov_method = c("projected", "optimized"),
                     estimator = "sdid", call = NULL) {
  cov_method <- rlang::arg_match(cov_method)
  if (!is.matrix(Y)) {
    cli::cli_abort("{.arg Y} must be a matrix.")
  }
  if (!(N0 >= 1 && T0 >= 1 && nrow(Y) > N0 && ncol(Y) > T0)) {
    cli::cli_abort(
      "Need {.arg N0} and {.arg T0} of at least 1, with {.arg N0} < nrow(Y) and {.arg T0} < ncol(Y)."
    )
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
  if (!is.null(cluster) && length(cluster) != nrow(Y)) {
    cli::cli_abort("{.arg cluster} must have one entry per unit (length {nrow(Y)}).")
  }

  # Projected covariates (Kranz 2022; the "projected" option in Stata sdid):
  # estimate beta from a two-way-FE regression over the not-yet-treated cells,
  # residualise, and run plain SDID on the adjusted outcome. The optimized method
  # (Arkhangelsky et al.; Stata's default) instead solves beta jointly inside the
  # covariate solver. `Yw` is the working outcome.
  ncov <- dim(X)[3]
  projected <- ncov > 0 && cov_method == "projected"
  beta_proj <- NULL
  Yw <- Y
  if (projected) {
    # Block W = 0 mask: every control cell, plus treated units' pre-periods.
    w0 <- !((row(Y) > N0) & (col(Y) > T0))
    beta_proj <- project_beta(Y, X, w0)
    check_projected_beta(beta_proj, X)
    for (k in seq_len(ncov)) Yw <- Yw - beta_proj[k] * X[, , k]
    if (missing(noise.level)) {
      noise.level <- default_noise(Yw, N0, T0)
    }
  }

  # Force and validate the noise scale before it feeds the regularisation. A
  # non-finite or non-positive scale means the pre-treatment control outcomes do
  # not vary, so the penalties (and the estimate) are undefined.
  noise.level <- noise.level
  if (!is.finite(noise.level) || noise.level <= 0) {
    cli::cli_abort(c(
      "Cannot determine a noise scale from the pre-treatment control outcomes.",
      "i" = "The outcome has (near) zero variation there, so the regularisation is \\
             undefined. Check for a constant or mis-joined {.arg outcome}."
    ))
  }

  lambda.warm <- if (is.null(weights$lambda)) numeric(0) else as.double(weights$lambda)
  omega.warm <- if (is.null(weights$omega)) numeric(0) else as.double(weights$omega)

  if (ncov == 0 || projected) {
    use.sparsify <- !is.null(sparsify)
    if (is.null(sparsify)) {
      max.iter.pre.sparsify <- max.iter
    }
    fit <- sdid_estimate_rs(
      Yw, as.integer(N0), as.integer(T0),
      zeta.lambda, zeta.omega, lambda.intercept, omega.intercept,
      update.lambda, update.omega, min.decrease,
      as.integer(max.iter), as.integer(max.iter.pre.sparsify), use.sparsify,
      lambda.warm, omega.warm
    )
    out.weights <- list(
      lambda = fit$lambda,
      omega = fit$omega,
      beta = if (projected) beta_proj else numeric(0),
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

  estimate <- new_sdid(
    matrix(fit$estimate),
    estimator = estimator,
    weights = out.weights,
    setup = list(Y = Y, X = X, N0 = N0, T0 = T0, cluster = cluster),
    opts = list(zeta.omega = zeta.omega, zeta.lambda = zeta.lambda,
                omega.intercept = omega.intercept, lambda.intercept = lambda.intercept,
                update.omega = update.omega, update.lambda = update.lambda,
                min.decrease = min.decrease, max.iter = max.iter,
                cov_method = cov_method),
    call = call
  )
  if (!isFALSE(se) && !is.null(se)) {
    attr(estimate, "inference") <- attach_inference(estimate, se, se.replications)
  }
  estimate
}

# Translate a method ("sdid"/"sc"/"did") into the weight/regularisation preset
# that defines that estimator. User-supplied `...` overrides the preset.
method_preset <- function(method, N0, T0) {
  switch(method,
    sdid = list(),
    sc = list(eta.omega = 1e-6, omega.intercept = FALSE,
              weights = list(lambda = rep(0, T0))),
    did = list(weights = list(lambda = rep(1 / T0, T0), omega = rep(1 / N0, N0)))
  )
}

# Compute a standard error to carry with the estimate. `se` is TRUE (auto
# method) or a method name. Records the method and replications used so it can
# be reported faithfully.
attach_inference <- function(object, se, replications) {
  method <- if (isTRUE(se)) select_se_method(object) else se
  list(method = method, replications = replications,
       se = standard_error(object, method, replications))
}

# --- internal helpers -------------------------------------------------------

# Noise scale (synthdid default): SD of the control units' pre-period first
# differences. With a single pre-period there are no first differences, so fall
# back to the cross-sectional SD of the control pre-period level.
default_noise <- function(Y, N0, T0) {
  pre <- Y[seq_len(N0), seq_len(T0), drop = FALSE]
  if (T0 >= 2) {
    stats::sd(apply(pre, 1, diff))
  } else {
    stats::sd(pre[, 1])
  }
}

# Projected-covariate OLS returns NA coefficients for columns aliased by another
# covariate or by the unit/time fixed effects (collinear or constant). Left
# unchecked these poison the working outcome with NA and surface as an opaque
# Rust "Must not be NA." Abort early, naming the offending covariate(s).
check_projected_beta <- function(beta, X) {
  if (!anyNA(beta)) {
    return(invisible())
  }
  labs <- dimnames(X)[[3]]
  if (is.null(labs)) labs <- paste0("X", seq_along(beta))
  bad <- labs[is.na(beta)]
  cli::cli_abort(c(
    "Projected covariate adjustment failed: {cli::qty(bad)}covariate{?s} {.val {bad}} {?is/are} collinear.",
    "i" = "Collinear with another covariate or with the unit/time fixed effects. Drop the \\
           {cli::qty(bad)}redundant covariate{?s}, or use {.code cov_method = \"optimized\"}."
  ))
}

# Projected-covariate coefficients (Kranz 2022): a single two-way fixed-effects
# OLS of the outcome on the covariates over the not-yet-treated cells (`w0` is
# the logical W_it == 0 mask: controls in every period plus treated units in
# their pre-periods), so beta reflects the covariate-outcome relationship
# uncontaminated by the treatment effect or the weight optimisation. Matches
# `lm(y ~ x + factor(time) + factor(unit), subset = W == 0)`. Returns a
# length-`ncov` vector.
project_beta <- function(Y, X, w0) {
  ncov <- dim(X)[3]
  sel <- as.vector(w0)
  yv <- as.vector(Y)[sel]
  xv <- vapply(seq_len(ncov), function(k) as.vector(X[, , k])[sel], numeric(sum(sel)))
  unit <- as.vector(row(Y))[sel]
  time <- as.vector(col(Y))[sel]
  design <- cbind(xv, stats::model.matrix(~ factor(unit) + factor(time)))
  unname(stats::lm.fit(design, yv)$coefficients[seq_len(ncov)])
}

new_sdid <- function(estimate, estimator, weights, setup, opts, call = NULL) {
  class(estimate) <- "sdid"
  attr(estimate, "estimator") <- estimator
  attr(estimate, "weights") <- weights
  attr(estimate, "setup") <- setup
  attr(estimate, "opts") <- opts
  attr(estimate, "call") <- call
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
