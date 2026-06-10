# Staggered-adoption SDID. Following the Stata sdid (Clarke et al.) and
# Arkhangelsky et al. (2021) Appendix: split the panel into adoption cohorts,
# estimate a single-block SDID for each cohort against the never-treated donors,
# and aggregate the cohort effects weighted by treated post-treatment cell count
# (N_treated * N_post). The single-block engine (sdid_fit, via run_sdid) is
# reused unchanged per cohort.
run_staggered <- function(panel, method, se, call, ...) {
  if (!is.null(se) && !isFALSE(se)) {
    cli::cli_warn(c(
      "Standard errors are not yet available for staggered adoption.",
      "i" = "Returning the point estimate; {.fn vcov} support is planned."
    ))
  }
  Y <- panel$Y
  X <- panel$X
  adopt <- panel$adopt
  never <- which(is.na(adopt))
  cohorts <- panel$cohorts
  T <- ncol(Y)

  blocks <- lapply(cohorts, function(a) {
    treated_a <- which(adopt == a)
    rows <- c(never, treated_a) # controls first, treated last
    fit <- run_sdid(
      Y[rows, , drop = FALSE], length(never), a - 1L,
      X[rows, , , drop = FALSE], method, se = NULL, call = NULL, ...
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

  new_sdid_staggered(
    att,
    estimator = method, blocks = blocks,
    setup = list(Y = Y, X = X, N0 = length(never), adopt = adopt, cohorts = cohorts),
    call = call
  )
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

# Guard: many single-block methods are not yet defined for staggered fits.
abort_if_staggered <- function(x, fn) {
  if (isTRUE(attr(x, "staggered"))) {
    cli::cli_abort(c(
      "{.fn {fn}} is not yet available for staggered-adoption fits.",
      "i" = "Use the per-cohort fits in {.code attr(x, \"blocks\")} for now."
    ))
  }
  invisible(x)
}
