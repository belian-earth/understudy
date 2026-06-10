# Conformal inference for the per-period counterfactual / treatment effect.
#
# Following Chernozhukov, Wuthrich & Zhu (2021), the per-period effect interval
# is obtained by inverting a permutation test on the counterfactual residuals.
# For SDID this collapses to a closed form: the unit weights (omega) are fit on
# pre-periods, the time weights (lambda) on control units, and the DiD level
# shift (delta) on pre-periods, so the residual u_t = treated_t - synthetic_t
# never uses the treated unit's outcome at t. Each u_t is therefore an honest
# prediction error, exchangeable (under the null of no effect) with the
# pre-period residuals, and the conformal interval is a residual-quantile band.
#
# Validity rests on that exchangeability. SDID's delta pins the lambda-weighted
# pre-period residuals to sum to zero, so exchangeability is approximate;
# `conformal_diagnostics()` measures it empirically (diagnostic C).

# Conformal interval offsets to add to the point effect, from a calibration
# vector of residuals, plus achievability/support diagnostics (A/B). For
# `score = "absolute"` the band is symmetric (|residual| quantile); for
# `"signed"` it uses separate lower/upper quantiles and can be asymmetric.
conformal_offsets <- function(resid_cal, conf.level, score) {
  n <- length(resid_cal)
  alpha <- 1 - conf.level
  # Nudge before ceil/floor so exact products (e.g. 0.95 * 20 = 19) are not
  # bumped to the next index by floating-point representation error.
  eps <- 1e-9
  if (score == "absolute") {
    s <- sort(abs(resid_cal))
    k <- ceiling(conf.level * (n + 1) - eps)
    achievable <- k <= n
    k_used <- min(k, n)
    q <- s[k_used]
    list(
      lower = -q, upper = q,
      level_requested = conf.level, level_achieved = k_used / (n + 1),
      achievable = achievable, support = n - k_used + 1, n = n, score = score
    )
  } else {
    s <- sort(resid_cal)
    k_hi <- ceiling((1 - alpha / 2) * (n + 1) - eps)
    k_lo <- floor((alpha / 2) * (n + 1) + eps)
    achievable <- k_hi <= n && k_lo >= 1
    k_hi_u <- min(k_hi, n)
    k_lo_u <- max(k_lo, 1)
    upper <- s[k_hi_u]
    lower <- s[k_lo_u]
    list(
      lower = -upper, upper = -lower,
      level_requested = conf.level, level_achieved = (k_hi_u - k_lo_u) / (n + 1),
      achievable = achievable, support = min(n - k_hi_u + 1, k_lo_u),
      n = n, score = score
    )
  }
}

# Two-sided conformal p-value for H0: per-period effect = 0, consistent with the
# chosen score (rank of the observed residual among the calibration residuals).
conformal_pvalues <- function(resid, pre, score) {
  n <- length(pre)
  vapply(resid, function(r) {
    if (score == "absolute") {
      (1 + sum(abs(pre) >= abs(r))) / (n + 1)
    } else {
      pl <- (1 + sum(pre <= r)) / (n + 1)
      pu <- (1 + sum(pre >= r)) / (n + 1)
      min(1, 2 * min(pl, pu))
    }
  }, numeric(1))
}

# Per-period conformal band for a fitted sdid. Returns the interval for the
# chosen `target` ("effect" = .resid, "counterfactual" = .fitted), a per-period
# conformal p-value, and the A/B diagnostics; warns when the requested level is
# not resolvable (A) or the band rests on too few residuals (B).
conformal_band <- function(object, conf.level, score, target) {
  p <- sdid_paths(object) # handles covariates; aborts on staggered
  resid <- p$treated - p$synthetic
  pre <- resid[p$period == "pre"]
  n <- length(pre)
  if (n < 2) {
    cli::cli_abort("Conformal intervals need at least 2 pre-periods; this fit has {n}.")
  }

  off <- conformal_offsets(pre, conf.level, score)
  half <- (off$upper - off$lower) / 2
  loo <- vapply(seq_len(n), function(i) {
    o <- conformal_offsets(pre[-i], conf.level, score)
    (o$upper - o$lower) / 2
  }, numeric(1))
  loo_sensitivity <- if (half > 0) max(abs(loo - half)) / half else NA_real_

  if (!off$achievable) {
    cli::cli_warn(c(
      "Requested {.val {conf.level}} confidence is not achievable with {n} pre-period{?s}.",
      "i" = "Widest exact conformal level is {.val {round(off$level_achieved, 3)}} \\
             ({score} score); returning that. Add pre-periods, lower {.arg conf.level}, \\
             or use {.code score = \"absolute\"} for finer resolution."
    ))
  }
  if (off$support <= 2) {
    cli::cli_warn(c(
      "Conformal band rests on only {off$support} pre-period residual{?s}.",
      "i" = "It is sensitive to a single point (leave-one-out width sensitivity \\
             {.val {round(loo_sensitivity, 2)}}). Treat the width as unstable."
    ))
  }

  if (target == "effect") {
    lower <- resid + off$lower
    upper <- resid + off$upper
  } else {
    lower <- p$synthetic - off$upper
    upper <- p$synthetic - off$lower
  }

  list(
    time = p$time, period = p$period,
    lower = lower, upper = upper,
    p.value = conformal_pvalues(resid, pre, score),
    info = list(
      method = "conformal", score = score, target = target,
      level_requested = off$level_requested, level_achieved = off$level_achieved,
      support = off$support, loo_sensitivity = loo_sensitivity, n_pre = n
    )
  )
}

#' Conformal calibration diagnostic for a synthdid counterfactual
#'
#' Empirically checks whether the per-period conformal intervals are calibrated
#' for a given fit (diagnostic C). Each pre-period is treated as an in-time
#' placebo where the true effect is zero: a leave-one-out conformal interval is
#' built from the other pre-period residuals, and we record whether it covers
#' zero. The empirical coverage should be close to the nominal level; a large
#' gap signals that the exchangeability assumption is failing for this fit
#' (typically the `lambda`-weighting heteroskedasticity), so the conformal
#' intervals should be read with caution.
#'
#' @param object A `sdid` fit (single-block; covariates allowed).
#' @param conf.level Nominal confidence level to check.
#' @param score Conformity score, `"absolute"` or `"signed"`, matching the
#'   intervals you intend to report.
#' @return A tibble with one row per pre-period (`time`, `residual`, `covered`),
#'   carrying attributes `nominal`, `empirical`, and `n`. Also emitted via
#'   [cli::cli_warn()] when empirical coverage departs from nominal by more than
#'   0.15.
#' @references Chernozhukov, Wuthrich, Zhu (2021). "An Exact and Robust Conformal
#'   Inference Method for Counterfactual and Synthetic Controls." JASA.
#' @seealso [augment.sdid()]
#' @export
conformal_diagnostics <- function(object, conf.level = 0.95,
                                  score = c("absolute", "signed")) {
  score <- rlang::arg_match(score)
  p <- sdid_paths(object)
  resid <- p$treated - p$synthetic
  pre <- resid[p$period == "pre"]
  n <- length(pre)
  if (n < 3) {
    cli::cli_abort("Conformal calibration needs at least 3 pre-periods; this fit has {n}.")
  }

  covered <- vapply(seq_len(n), function(i) {
    off <- conformal_offsets(pre[-i], conf.level, score)
    (pre[i] + off$lower) <= 0 && 0 <= (pre[i] + off$upper)
  }, logical(1))
  empirical <- mean(covered)

  if (abs(empirical - conf.level) > 0.15) {
    cli::cli_warn(c(
      "Conformal intervals may be miscalibrated for this fit.",
      "i" = "In-time placebo coverage is {.val {round(empirical, 2)}} versus a \\
             nominal {.val {conf.level}} over {n} pre-period{?s}. The \\
             exchangeability assumption looks strained; interpret bands cautiously."
    ))
  }

  out <- tibble::tibble(
    time = p$time[p$period == "pre"],
    residual = pre,
    covered = covered
  )
  attr(out, "nominal") <- conf.level
  attr(out, "empirical") <- empirical
  attr(out, "n") <- n
  out
}
