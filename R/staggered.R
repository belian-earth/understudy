# Staggered-adoption SDID. Following the Stata sdid (Clarke et al.) and
# Arkhangelsky et al. (2021) Appendix: split the panel into adoption cohorts,
# estimate a single-block SDID for each cohort against the never-treated donors,
# and aggregate the cohort effects weighted by treated post-treatment cell count
# (N_treated * N_post). The single-block engine (sdid_fit, via run_sdid) is
# reused unchanged per cohort.
run_staggered <- function(panel, method, se, call, ...) {
  Y <- panel$Y
  X <- panel$X
  adopt <- panel$adopt
  never <- which(is.na(adopt))
  cohorts <- panel$cohorts
  T <- ncol(Y)

  # Projected covariates: estimate one global beta over all not-yet-treated
  # cells (Kranz 2022 uses a single coefficient, as does Stata sdid for staggered
  # designs), residualise the outcome once, then fit each cohort plain on the
  # adjusted outcome. (Optimized covariates stay per-cohort, via run_sdid.)
  dots <- list(...)
  cov_method <- if (is.null(dots$cov_method)) "projected" else dots$cov_method
  beta <- numeric(0)
  if (dim(X)[3] > 0 && cov_method == "projected") {
    beta <- project_beta(Y, X, panel$W == 0)
    check_projected_beta(beta, X)
    for (k in seq_len(dim(X)[3])) Y <- Y - beta[k] * X[, , k]
    X <- array(dim = c(dim(Y), 0))
    dots$cov_method <- NULL
  }

  blocks <- lapply(cohorts, function(a) {
    treated_a <- which(adopt == a)
    rows <- c(never, treated_a) # controls first, treated last
    fit <- rlang::exec(
      run_sdid,
      Y[rows, , drop = FALSE], length(never), a - 1L,
      X[rows, , , drop = FALSE], method, se = NULL, call = NULL, !!!dots
    )
    list(
      adoption = colnames(Y)[a], cohort = a,
      n_treated = length(treated_a), n_post = T - (a - 1L),
      weight = length(treated_a) * (T - (a - 1L)),
      estimate = as.numeric(fit), fit = fit
    )
  })

  w <- vapply(blocks, function(b) b$weight, numeric(1))
  taus <- vapply(blocks, function(b) b$estimate, numeric(1))
  w <- w / sum(w)
  att <- sum(w * taus)
  for (i in seq_along(blocks)) blocks[[i]]$weight <- w[i]

  est <- new_sdid_staggered(
    att,
    estimator = method, blocks = blocks,
    setup = list(Y = Y, X = panel$X, N0 = length(never), adopt = adopt,
                 cohorts = cohorts, cluster = panel$cluster, beta = beta),
    call = call
  )
  if (!isFALSE(se) && !is.null(se)) {
    m <- if (isTRUE(se)) "bootstrap" else se
    attr(est, "inference") <- list(method = m, replications = 200,
                                   se = staggered_se(est, m, 200))
  }
  est
}

new_sdid_staggered <- function(att, estimator, blocks, setup, call = NULL) {
  est <- matrix(att)
  class(est) <- "sdid"
  attr(est, "estimator") <- estimator
  attr(est, "staggered") <- TRUE
  attr(est, "blocks") <- blocks
  attr(est, "setup") <- setup
  attr(est, "call") <- call
  est
}

# Per-cohort summary as a tidy tibble: adoption time, treated count, aggregation
# weight, and cohort effect.
staggered_table <- function(x) {
  blocks <- attr(x, "blocks")
  tibble::tibble(
    adoption = vapply(blocks, function(b) b$adoption, character(1)),
    n_treated = vapply(blocks, function(b) b$n_treated, numeric(1)),
    n_post = vapply(blocks, function(b) b$n_post, numeric(1)),
    weight = vapply(blocks, function(b) b$weight, numeric(1)),
    estimate = vapply(blocks, function(b) b$estimate, numeric(1))
  )
}

# Fixed-weight cohort effect under a resampled unit-index set `idx` (1-based
# rows of Y, possibly with duplicates). Reuses the cohort's point-estimate omega
# (renormalised over the surviving controls) and lambda; no re-solve. Returns
# the cohort tau and its aggregation weight (resampled treated count x post),
# or NULL if the cohort has no controls or no treated in this resample.
cohort_tau <- function(Y, never, treated_a, omega_a, lambda_a, a, T, idx) {
  ctrl <- idx[idx %in% never]
  trt <- idx[idx %in% treated_a]
  if (length(ctrl) == 0 || length(trt) == 0) {
    return(NULL)
  }
  om <- omega_a[match(ctrl, never)]
  om <- om / sum(om)
  t1 <- T - (a - 1L)
  colv <- c(-lambda_a, rep(1 / t1, t1))
  rowv <- c(-om, rep(1 / length(trt), length(trt)))
  yb <- rbind(Y[ctrl, , drop = FALSE], Y[trt, , drop = FALSE])
  list(tau = as.numeric(rowv %*% yb %*% colv), w = length(trt) * t1)
}

# Standard error of the aggregated staggered ATT. Resampling indices are drawn
# in R (reproducible with set.seed); each replication reuses the fixed per-cohort
# weights and re-aggregates. Follows the Stata sdid staggered approach.
staggered_se <- function(object, method, replications) {
  method <- if (is.null(method)) {
    "bootstrap"
  } else {
    rlang::arg_match(method, c("bootstrap", "jackknife", "placebo"))
  }
  setup <- attr(object, "setup")
  blocks <- attr(object, "blocks")
  Y <- setup$Y
  adopt <- setup$adopt
  never <- which(is.na(adopt))
  T <- ncol(Y)
  N <- nrow(Y)

  # Resampling groups: one per cluster, or per unit (singleton) by default.
  # Singleton groups make cluster resampling RNG-identical to unit resampling.
  groups <- if (is.null(setup$cluster)) {
    as.list(seq_len(N))
  } else {
    unname(split(seq_len(N), setup$cluster))
  }
  G <- length(groups)

  X <- setup$X
  ncov <- dim(X)[3]
  cw <- lapply(blocks, function(b) {
    beta_b <- attr(b$fit, "weights")$beta
    # Optimized covariates store a per-cohort beta on the fit but leave setup$Y
    # raw, so residualise each cohort's outcome by its beta here: the resampled
    # SE is then computed on the same covariate-adjusted outcome that produced
    # the point estimate (verified: residualise-then-contract with the fixed
    # weights reproduces the cohort tau exactly). Projected already residualised
    # setup$Y once and carries no per-fit beta, so it is left untouched.
    Yb <- Y
    if (ncov > 0 && length(beta_b) == ncov) {
      for (k in seq_len(ncov)) Yb <- Yb - beta_b[k] * X[, , k]
    }
    list(a = b$cohort, treated = which(adopt == b$cohort),
         omega = attr(b$fit, "weights")$omega,
         lambda = attr(b$fit, "weights")$lambda, Y = Yb)
  })
  att_for <- function(idx) {
    taus <- numeric(0)
    ws <- numeric(0)
    for (b in cw) {
      r <- cohort_tau(b$Y, never, b$treated, b$omega, b$lambda, b$a, T, idx)
      if (!is.null(r)) {
        taus <- c(taus, r$tau)
        ws <- c(ws, r$w)
      }
    }
    if (length(taus) == 0) NA_real_ else sum(ws * taus) / sum(ws)
  }

  if (method == "jackknife") {
    est <- vapply(seq_len(G), function(g) att_for(unlist(groups[-g])), numeric(1))
    if (anyNA(est)) {
      return(staggered_na_warn("jackknife"))
    }
    sqrt(((G - 1) / G) * (G - 1) * stats::var(est))
  } else if (method == "placebo") {
    # Assign the observed cohort structure (same per-cohort counts) to randomly
    # chosen never-treated units; the rest are placebo controls. Reuse fixed
    # weights; aggregate with the real N_tr * T_post weights.
    if (!is.null(setup$cluster) && G < N) {
      cli::cli_warn(c(
        "Clustered placebo standard errors are not yet implemented.",
        "i" = "Reporting the unit-level placebo SE; for clustered inference use \\
               {.code method = \"bootstrap\"} or {.code \"jackknife\"}."
      ))
    }
    n_a <- vapply(cw, function(b) length(b$treated), integer(1))
    N1 <- sum(n_a)
    if (length(never) <= N1) {
      cli::cli_warn(c(
        "The {.val placebo} standard error needs more never-treated controls than treated units; returning NA.",
        "i" = "Have {length(never)} controls and {N1} treated."
      ))
      return(NA_real_)
    }
    est <- numeric(replications)
    for (b in seq_len(replications)) {
      perm <- sample(never)
      ctrl <- perm[(N1 + 1L):length(never)]
      pos <- 0L
      taus <- numeric(length(cw))
      ws <- numeric(length(cw))
      for (i in seq_along(cw)) {
        trt <- perm[(pos + 1L):(pos + n_a[i])]
        pos <- pos + n_a[i]
        r <- placebo_cohort_tau(cw[[i]]$Y, never, ctrl, trt, cw[[i]]$omega, cw[[i]]$lambda, cw[[i]]$a, T)
        taus[i] <- r$tau
        ws[i] <- r$w
      }
      est[b] <- sum(ws * taus) / sum(ws)
    }
    sqrt((replications - 1) / replications) * stats::sd(est)
  } else {
    est <- numeric(replications)
    b <- 0L
    while (b < replications) {
      a <- att_for(unlist(groups[sample.int(G, G, replace = TRUE)]))
      if (!is.na(a)) {
        b <- b + 1L
        est[b] <- a
      }
    }
    sqrt((replications - 1) / replications) * stats::sd(est)
  }
}

# Fixed-weight cohort effect for a placebo design: explicit control and
# (pseudo-)treated unit sets drawn from the never-treated pool.
placebo_cohort_tau <- function(Y, never, ctrl_units, trt_units, omega_a, lambda_a, a, T) {
  om <- omega_a[match(ctrl_units, never)]
  om <- om / sum(om)
  t1 <- T - (a - 1L)
  colv <- c(-lambda_a, rep(1 / t1, t1))
  rowv <- c(-om, rep(1 / length(trt_units), length(trt_units)))
  yb <- rbind(Y[ctrl_units, , drop = FALSE], Y[trt_units, , drop = FALSE])
  list(tau = as.numeric(rowv %*% yb %*% colv), w = length(trt_units) * t1)
}

staggered_na_warn <- function(method) {
  cli::cli_warn("The {.val {method}} standard error is undefined for this design; returning NA.")
  NA_real_
}

# Guard: many single-block methods are not yet defined for staggered fits.
abort_if_staggered <- function(x, fn, call = rlang::caller_env()) {
  if (isTRUE(attr(x, "staggered"))) {
    cli::cli_abort(c(
      "{.fn {fn}} is not yet available for staggered-adoption fits.",
      "i" = "For per-cohort weights and fits, use {.code attr(x, \"blocks\")[[i]]$fit}."
    ), call = call)
  }
  invisible(x)
}
