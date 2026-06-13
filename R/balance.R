# Covariate / pre-outcome balance for a fitted single-block sdid. Standardized
# mean differences between the treated unit(s) and the omega-weighted synthetic
# control, on each covariate and on the pre-period outcome level. Ported from
# mlsynth's compute_smd (Greathouse): weighted treated and control means
# differenced and scaled by the cross-control dispersion.

#' Covariate and pre-outcome balance
#'
#' Standardized mean differences (SMD) between the treated unit(s) and the
#' synthetic control, the matching-style balance check that complements the
#' pre-treatment fit reported by [glance()]. For each balancing variable the
#' treated mean (uniform over treated units) and the synthetic-control mean
#' (`omega`-weighted over donors) are differenced and divided by the
#' cross-control standard deviation. A small `|SMD|` (a common rule of thumb is
#' below 0.1) indicates the synthetic control reproduces the treated unit on
#' that variable.
#'
#' Balancing variables are each covariate (its per-unit pre-period mean) and the
#' pre-period outcome. Because SDID permits a difference-in-differences intercept
#' (a level offset between treated and donors), the outcome row compares the
#' treated unit to the actual delta-shifted counterfactual the fit reports, not
#' the raw donor level; otherwise a sound fit would register as poor balance.
#' Covariate-adjusted outcomes are used when the fit carries covariates.
#'
#' @param object A single-block `sdid`.
#' @param ... Ignored.
#' @return A tibble (class `sdid_balance`) with columns `variable`, `treated`,
#'   `control`, and `smd`, carrying the worst-case `|SMD|` as the `smd.abs.max`
#'   attribute.
#' @references mlsynth covariate balance (Greathouse); Abadie (2021) balance
#'   tables for synthetic control.
#' @examples
#' e <- sdid(panel_matrices(california_prop99)$Y, 38, 19)
#' balance(e)
#' @export
balance <- function(object, ...) {
  abort_if_staggered(object, "balance")
  setup <- attr(object, "setup")
  w <- attr(object, "weights")
  Y <- setup$Y
  N0 <- setup$N0
  T0 <- setup$T0
  N <- nrow(Y)

  # Covariate-adjusted outcomes, as used by the counterfactual paths.
  Yadj <- Y
  if (dim(setup$X)[3] > 0) {
    for (k in seq_len(dim(setup$X)[3])) Yadj <- Yadj - w$beta[k] * setup$X[, , k]
  }

  ctrl_rows <- seq_len(N0)
  trt_rows <- (N0 + 1):N
  omega <- w$omega / sum(w$omega)
  pre <- seq_len(T0)

  smd_row <- function(treated_mean, control_mean, scale) {
    if (!is.finite(scale) || scale < 1e-12) scale <- 1
    c(treated = treated_mean, control = control_mean,
      smd = (treated_mean - control_mean) / scale)
  }

  # Outcome balance uses the actual delta-shifted counterfactual SDID reports,
  # not the raw donor level. SDID permits a difference-in-differences intercept,
  # so a raw-level mean difference would mislabel a good fit; the proper
  # counterfactual already absorbs the intercept, leaving the residual pre-period
  # gap as the meaningful imbalance.
  p <- sdid_paths(object)
  ctrl_pre_means <- rowMeans(Yadj[ctrl_rows, pre, drop = FALSE])
  rows <- list("outcome (pre)" = smd_row(
    mean(p$treated[pre]), mean(p$synthetic[pre]), stats::sd(ctrl_pre_means)
  ))

  if (dim(setup$X)[3] > 0) {
    xnames <- dimnames(setup$X)[[3]]
    if (is.null(xnames)) xnames <- paste0("X", seq_len(dim(setup$X)[3]))
    for (k in seq_len(dim(setup$X)[3])) {
      v <- rowMeans(setup$X[, pre, k, drop = FALSE])
      rows[[xnames[k]]] <- smd_row(
        mean(v[trt_rows]), sum(omega * v[ctrl_rows]), stats::sd(v[ctrl_rows])
      )
    }
  }

  m <- vapply(rows, identity, numeric(3))
  out <- tibble::tibble(
    variable = names(rows),
    treated = m["treated", ],
    control = m["control", ],
    smd = m["smd", ]
  )
  attr(out, "smd.abs.max") <- max(abs(out$smd))
  class(out) <- c("sdid_balance", class(out))
  out
}

#' @method print sdid_balance
#' @export
print.sdid_balance <- function(x, ...) {
  cli::cli_text("{.strong Balance} (standardized mean differences, treated vs synthetic)")
  worst <- attr(x, "smd.abs.max")
  flag <- if (worst < 0.1) "good (<0.1)" else if (worst < 0.25) "moderate" else "poor (>0.25)"
  cli::cli_text("Worst |SMD| {.val {round(worst, 3)}}: {flag}")
  NextMethod()
}
