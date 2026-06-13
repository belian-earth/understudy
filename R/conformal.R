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

# Per-period scale for normalized ("studentized") conformal: the idiosyncratic
# volatility of the control units at each period, from the cross-control SD of
# the two-way (unit + time) demeaned, covariate-adjusted control outcomes. Only
# the relative shape across periods matters (the absolute level is absorbed by
# the conformal quantile), so this widens the band where the data warrant it
# (e.g. persistent outcomes whose controls diverge with horizon) and stays flat
# otherwise. Falls back to a constant scale when there are too few controls.
period_scale <- function(object) {
  setup <- attr(object, "setup")
  w <- attr(object, "weights")
  Y <- setup$Y
  if (dim(setup$X)[3] > 0) {
    for (k in seq_len(dim(setup$X)[3])) Y <- Y - w$beta[k] * setup$X[, , k]
  }
  ctrl <- Y[seq_len(setup$N0), , drop = FALSE]
  nt <- ncol(ctrl)
  if (nrow(ctrl) < 2) {
    cli::cli_warn("Normalized conformal needs at least 2 controls; using a constant scale.")
    return(rep(1, nt))
  }
  rm <- rowMeans(ctrl)
  cm <- colMeans(ctrl)
  gm <- mean(ctrl)
  resid <- ctrl - matrix(rm, nrow(ctrl), nt) -
    matrix(cm, nrow(ctrl), nt, byrow = TRUE) + gm
  sigma <- unname(apply(resid, 2, stats::sd))
  flr <- max(sigma) * 1e-6
  pmax(sigma, if (is.finite(flr) && flr > 0) flr else 1e-8)
}

# Resolve a score to (per-period scale vector, quantile score type). The score
# names two independent axes: a "normalized" prefix studentizes by
# period_scale() (else a constant scale), and a "signed" component uses the
# asymmetric quantile (else the symmetric absolute quantile). So "normalized",
# "absolute", "signed", and "normalized-signed" span the four combinations.
conformal_scale <- function(object, score, n_periods) {
  list(
    sigma = if (grepl("normalized", score)) period_scale(object) else rep(1, n_periods),
    qtype = if (grepl("signed", score)) "signed" else "absolute"
  )
}

# Per-period conformal band for a fitted sdid. Returns the interval for the
# chosen `target` ("effect" = .resid, "counterfactual" = .fitted), a per-period
# conformal p-value, and the A/B diagnostics; warns when the requested level is
# not resolvable (A) or the band rests on too few residuals (B).
conformal_band <- function(object, conf.level, score, target) {
  p <- sdid_paths(object) # handles covariates; aborts on staggered
  resid <- p$treated - p$synthetic
  is_pre <- p$period == "pre"
  n <- sum(is_pre)
  if (n < 2) {
    cli::cli_abort("Conformal intervals need at least 2 pre-periods; this fit has {n}.")
  }

  sc <- conformal_scale(object, score, length(resid))
  sigma <- sc$sigma
  scaled_pre <- resid[is_pre] / sigma[is_pre]

  off <- conformal_offsets(scaled_pre, conf.level, sc$qtype)
  half <- (off$upper - off$lower) / 2
  loo <- vapply(seq_len(n), function(i) {
    o <- conformal_offsets(scaled_pre[-i], conf.level, sc$qtype)
    (o$upper - o$lower) / 2
  }, numeric(1))
  loo_sensitivity <- if (half > 0) max(abs(loo - half)) / half else NA_real_

  if (!off$achievable) {
    alpha <- 1 - conf.level
    achieved <- round(off$level_achieved, 3)
    if (sc$qtype == "signed") {
      # Asymmetric scores resolve each tail at alpha/2, so they need ~twice the
      # calibration residuals of a symmetric score. Point at the symmetric
      # counterpart of the user's own score so studentization is preserved.
      n_min <- ceiling(2 / alpha - 1)
      symm <- if (grepl("normalized", score)) "normalized" else "absolute"
      hint <- sprintf('score = "%s"', symm)
      note <- if (symm == "normalized") " (keeps the studentization)" else ""
      cli::cli_warn(c(
        "Requested {.val {conf.level}} confidence is not achievable with {n} pre-period{?s} ({.val {score}} score).",
        "i" = "The signed (asymmetric) score resolves each tail separately, so a two-sided \\
               {.val {conf.level}} band needs at least {n_min} calibration residuals; you have {n}.",
        "i" = "Returning the widest exact level, {.val {achieved}}. To reach {.val {conf.level}} \\
               at this sample size use the symmetric {.code {hint}}{note}, or add \\
               pre-periods / lower {.arg conf.level}."
      ))
    } else {
      n_min <- ceiling(conf.level / alpha)
      cli::cli_warn(c(
        "Requested {.val {conf.level}} confidence is not achievable with {n} pre-period{?s} ({.val {score}} score).",
        "i" = "A symmetric {.val {conf.level}} band needs at least {n_min} calibration \\
               residuals; you have {n}. Returning the widest exact level, {.val {achieved}}.",
        "i" = "Add pre-periods or lower {.arg conf.level}."
      ))
    }
  }
  if (off$support <= 2) {
    cli::cli_warn(c(
      "Conformal band rests on only {off$support} pre-period residual{?s}.",
      "i" = "It is sensitive to a single point (leave-one-out width sensitivity \\
             {.val {round(loo_sensitivity, 2)}}). Treat the width as unstable."
    ))
  }

  # Offsets are in scale units; widen per period by sigma_t (constant for the
  # non-normalized scores, since sigma == 1 there).
  lower_t <- off$lower * sigma
  upper_t <- off$upper * sigma
  if (target == "effect") {
    lower <- resid + lower_t
    upper <- resid + upper_t
  } else {
    lower <- p$synthetic - upper_t
    upper <- p$synthetic - lower_t
  }

  list(
    time = p$time, period = p$period,
    lower = lower, upper = upper,
    p.value = conformal_pvalues(resid / sigma, scaled_pre, sc$qtype),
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
#' @param score Conformity score to check, one of `"normalized"` (default),
#'   `"absolute"`, `"signed"`, or `"normalized-signed"`, matching the intervals
#'   you intend to report.
#' @return A tibble with one row per pre-period (`time`, `residual`, `covered`),
#'   carrying attributes `nominal`, `empirical`, and `n`. Also emitted via
#'   [cli::cli_warn()] when empirical coverage departs from nominal by more than
#'   0.15.
#' @references Chernozhukov, Wuthrich, Zhu (2021). "An Exact and Robust Conformal
#'   Inference Method for Counterfactual and Synthetic Controls." JASA.
#' @seealso [augment.sdid()]
#' @export
conformal_diagnostics <- function(object, conf.level = 0.95,
                                  score = c("normalized", "absolute", "signed",
                                            "normalized-signed")) {
  score <- rlang::arg_match(score)
  p <- sdid_paths(object, "conformal_diagnostics")
  resid <- p$treated - p$synthetic
  is_pre <- p$period == "pre"
  pre <- resid[is_pre]
  n <- length(pre)
  if (n < 3) {
    cli::cli_abort("Conformal calibration needs at least 3 pre-periods; this fit has {n}.")
  }
  sc <- conformal_scale(object, score, length(resid))
  sigma_pre <- sc$sigma[is_pre]
  scaled <- pre / sigma_pre

  covered <- vapply(seq_len(n), function(i) {
    off <- conformal_offsets(scaled[-i], conf.level, sc$qtype)
    (pre[i] + off$lower * sigma_pre[i]) <= 0 &&
      0 <= (pre[i] + off$upper * sigma_pre[i])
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

#' Whole-path conformal test for a synthdid effect
#'
#' A joint, serial-correlation-robust test of the null of no post-period effect,
#' and a confidence interval for the average post-period effect, by moving-block
#' permutation (Chernozhukov, Wuthrich & Zhu 2021). The per-period intervals from
#' [augment.sdid()] are pointwise and so carry a multiplicity problem across
#' periods; this gives a single p-value for "is there any effect" instead.
#'
#' The statistic is the mean squared (studentized, when `score = "normalized"`)
#' residual over the length-`block` window at the treatment onset. The reference
#' distribution comes from evaluating it under every cyclic shift of the residual
#' series, which preserves local serial dependence and resolves the p-value to
#' `1/T` (T periods). The average-effect interval inverts the same test over a
#' constant post-period shift; with `score = "normalized"` the average is
#' precision-weighted by the per-period scale.
#'
#' @param object A `sdid` fit (single-block; covariates allowed).
#' @param level Confidence level for the average-effect interval.
#' @param score `"normalized"` (default, studentized) or `"absolute"`.
#' @param block Block length; defaults to the number of post-treatment periods.
#' @return A list of class `conformal_test` with `p.value` (no-effect null),
#'   `estimate` (average post-period effect, `NA` if `block` differs from the
#'   post length), `conf.low`/`conf.high`, the `level`, the `block` length, and
#'   `n_perm` (the number of cyclic shifts).
#' @references Chernozhukov, Wuthrich, Zhu (2021). "An Exact and Robust Conformal
#'   Inference Method for Counterfactual and Synthetic Controls." JASA.
#' @seealso [augment.sdid()], [conformal_diagnostics()]
#' @export
conformal_test <- function(object, level = 0.95,
                           score = c("normalized", "absolute"), block = NULL) {
  score <- rlang::arg_match(score)
  p <- sdid_paths(object, "conformal_test")
  resid <- p$treated - p$synthetic
  is_pre <- p$period == "pre"
  t0 <- sum(is_pre)
  t1 <- sum(!is_pre)
  L <- if (is.null(block)) t1 else as.integer(block)
  if (L < 1) {
    cli::cli_abort("{.arg block} must be a positive integer.")
  }
  if (t0 < L) {
    cli::cli_abort(c(
      "The moving-block test needs at least {L} pre-period{?s} (the block length); this fit has {t0}.",
      "i" = "Lower {.arg block} or use a design with more pre-periods."
    ))
  }

  nt <- length(resid)
  sc <- conformal_scale(object, score, nt)
  sigma <- sc$sigma
  post <- which(!is_pre)

  # Moving-block reference by cyclic shifts of the residual series (CWZ 2021):
  # the statistic is the mean squared studentized residual over the length-L
  # block at the treatment onset, evaluated under every cyclic position. This
  # respects serial dependence and gives `nt` reference values (so the p-value
  # resolves to 1/nt rather than to the far coarser pre-window count).
  block_stats <- function(a) {
    u <- resid
    u[post] <- u[post] - a
    u <- u / sigma
    uu <- c(u, u)
    vapply(seq_len(nt), function(s) mean(uu[s:(s + L - 1)]^2), numeric(1))
  }
  # The observed block starts at the first post period (onset).
  onset <- t0 + 1L
  pval_at <- function(a) {
    s <- block_stats(a)
    mean(s >= s[onset])
  }
  p.value <- pval_at(0)

  conf.low <- NA_real_
  conf.high <- NA_real_
  estimate <- NA_real_
  if (L == t1) {
    # Average post-period effect (precision-weighted minimiser of the onset
    # block statistic) and its interval, by inverting the same test over a
    # constant post-period shift.
    wt <- 1 / sigma[post]^2
    estimate <- sum(resid[post] * wt) / sum(wt)
    alpha <- 1 - level
    spread <- stats::sd(resid) + abs(estimate)
    repeat {
      grid <- estimate + seq(-1, 1, length.out = 401) * (8 * spread)
      keep <- grid[vapply(grid, pval_at, numeric(1)) > alpha]
      if (!length(keep)) break
      if (min(keep) > grid[1] && max(keep) < grid[length(grid)]) {
        conf.low <- min(keep)
        conf.high <- max(keep)
        break
      }
      spread <- spread * 2 # widen until the accepted region is interior
    }
  }

  structure(
    list(
      p.value = p.value, estimate = estimate,
      conf.low = conf.low, conf.high = conf.high,
      level = level, block = L, n_perm = nt, score = score
    ),
    class = "conformal_test"
  )
}

#' @rdname conformal_test
#' @param x A `conformal_test`.
#' @param digits Significant digits for printing.
#' @param ... Ignored.
#' @method print conformal_test
#' @export
print.conformal_test <- function(x, digits = 3, ...) {
  items <- c(
    "H0 (no effect)" = "p = {format(x$p.value, digits = digits)} \\
                        ({x$score}, block {x$block}, {x$n_perm} shift{?s})"
  )
  if (!is.na(x$estimate)) {
    ci <- if (is.na(x$conf.low)) {
      "empty (effect exceeds the null at every constant level)"
    } else {
      sprintf("[%s, %s]", format(x$conf.low, digits = digits),
              format(x$conf.high, digits = digits))
    }
    items["Avg. post effect"] <- paste0(
      "{format(x$estimate, digits = digits)} ({round(100 * x$level)}% CI ", ci, ")"
    )
  }
  lines <- cli::cli_fmt({
    cli::cli_rule(left = "{.strong Conformal whole-path test}")
    cli::cli_dl(items)
  })
  cat(lines, sep = "\n")
  cat("\n")
  invisible(x)
}
