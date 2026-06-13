# Design diagnostics: serial-correlation summary and minimum-detectable-effect
# power analysis. Ported from the mlsynth power modules (Greathouse), adapted to
# the SDID counterfactual: the noise scale and serial correlation are read from
# the pre-treatment gap (the periods on which no treatment effect is present),
# and the MDE is the analytical Gaussian effect size a design of this noise and
# horizon could detect at the requested power.

# Lag-1 autocorrelation of a residual series, clipped to (-0.99, 0.99). Returns
# 0 for a degenerate (constant or length < 2) series.
ar1_coef <- function(r) {
  r <- as.numeric(r)
  if (length(r) < 2) {
    return(0)
  }
  den <- sum(r * r)
  if (den <= 1e-12) {
    return(0)
  }
  num <- sum(r[-length(r)] * r[-1])
  max(-0.99, min(0.99, num / den))
}

# Var(mean of T AR(1) periods) / sigma^2. Reduces to 1/T when rho = 0; inflates
# it for positive serial correlation. T = 1 gives 1.
variance_inflation <- function(T, rho) {
  if (T <= 0) {
    return(0)
  }
  if (T == 1 || abs(rho) < 1e-12) {
    return(1 / T)
  }
  k <- seq_len(T - 1)
  (1 + 2 * sum((1 - k / T) * rho^k)) / T
}

#' Minimum-detectable-effect power analysis
#'
#' For a fitted single-block `sdid`, the smallest treatment effect the design
#' could detect at a given power, and how that threshold shrinks with the
#' post-treatment horizon. This is the lens for interpreting a non-significant
#' result: it distinguishes a genuine null from an underpowered one.
#'
#' The noise scale `sigma` and lag-1 autocorrelation `rho` are estimated from
#' the pre-treatment gap (where, under the design, no effect is present). The
#' minimum detectable effect at horizon `T` is
#' \deqn{\mathrm{MDE}(T) = (z_{1-\alpha/2} + z_{power})\, \sigma \sqrt{\mathrm{VIF}(T, \rho)},}
#' where the variance-inflation factor `VIF(T, rho)` is the variance of the mean
#' of `T` AR(1) periods relative to `sigma^2` (it equals `1/T` with no serial
#' correlation, and is larger when the gap is persistent). `power` reports the
#' power the design has to detect its own realised ATT at each horizon.
#'
#' @param object A single-block `sdid`.
#' @param alpha Two-sided significance level.
#' @param power Target power for the minimum detectable effect.
#' @param horizons Post-treatment horizons (in periods) at which to evaluate the
#'   MDE; defaults to every realised post-period (`1:n_post`).
#' @param ... Ignored.
#' @return A tibble (class `power_analysis`) with one row per horizon: `horizon`,
#'   `se` (standard error of the mean post gap), `mde` (minimum detectable
#'   effect on the outcome scale), `mde.percent` (as a percent of the mean
#'   post-period counterfactual), and `power`. Carries `sigma`, `rho`, `alpha`,
#'   `power.target`, `baseline`, and the realised `n.post` as attributes.
#' @references Chernozhukov, Wuthrich & Zhu (2021); the mlsynth power modules
#'   (Greathouse).
#' @examples
#' e <- sdid(panel_matrices(california_prop99)$Y, 38, 19)
#' power_analysis(e)
#' @export
power_analysis <- function(object, alpha = 0.05, power = 0.80,
                           horizons = NULL, ...) {
  abort_if_staggered(object, "power_analysis")
  p <- sdid_paths(object)
  pre <- p$period == "pre"
  post <- p$period == "post"
  gap <- p$treated - p$synthetic
  pre_gap <- gap[pre]

  n_post <- sum(post)
  sigma <- stats::sd(pre_gap)
  rho <- ar1_coef(pre_gap)
  baseline <- mean(p$synthetic[post])
  att <- as.numeric(object)

  if (is.null(horizons)) {
    horizons <- seq_len(max(n_post, 1L))
  }
  horizons <- sort(unique(as.integer(horizons[horizons >= 1])))

  z_a <- stats::qnorm(1 - alpha / 2)
  z_p <- stats::qnorm(power)
  factor <- z_a + z_p

  se <- sigma * sqrt(vapply(horizons, variance_inflation, numeric(1), rho = rho))
  mde <- factor * se
  mde_pct <- if (is.finite(baseline) && baseline != 0) 100 * mde / baseline else NA_real_
  # Power to detect the design's own realised ATT at each horizon.
  z <- abs(att) / se
  pwr <- stats::pnorm(z - z_a) + stats::pnorm(-z - z_a)

  out <- tibble::tibble(
    horizon = horizons,
    se = se,
    mde = mde,
    mde.percent = mde_pct,
    power = pwr
  )
  attr(out, "sigma") <- sigma
  attr(out, "rho") <- rho
  attr(out, "alpha") <- alpha
  attr(out, "power.target") <- power
  attr(out, "baseline") <- baseline
  attr(out, "n.post") <- n_post
  class(out) <- c("power_analysis", class(out))
  out
}

#' @method print power_analysis
#' @export
print.power_analysis <- function(x, ...) {
  np <- attr(x, "n.post")
  head <- x[x$horizon == np, , drop = FALSE]
  cli::cli_text("{.strong Power analysis} (minimum detectable effect)")
  cli::cli_text(
    "Noise SD {.val {round(attr(x, 'sigma'), 4)}}, ",
    "serial correlation (AR1) {.val {round(attr(x, 'rho'), 3)}}, ",
    "alpha {.val {attr(x, 'alpha')}}, power {.val {attr(x, 'power.target')}}"
  )
  if (nrow(head) == 1) {
    pct <- if (is.na(head$mde.percent)) "" else
      sprintf(" (%.1f%% of counterfactual)", head$mde.percent)
    cli::cli_text(
      "At the realised horizon ({np} period{?s}): MDE {.val {round(head$mde, 4)}}",
      pct, ", power to detect the observed ATT {.val {round(head$power, 3)}}"
    )
  }
  NextMethod()
}
