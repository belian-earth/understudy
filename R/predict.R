# Treated and synthetic-control trajectories underlying predict/fitted/
# residuals/augment. The synthetic control is shifted by the DiD baseline (the
# lambda-weighted pre-period gap) so it is the proper counterfactual for the
# treated average: aligned in the pre-period, with the post-period gap being the
# dynamic treatment effect.
sdid_paths <- function(object) {
  abort_if_staggered(object, "predict")
  setup <- attr(object, "setup")
  w <- attr(object, "weights")
  Y <- setup$Y
  N0 <- setup$N0
  T0 <- setup$T0
  N <- nrow(Y)
  T <- ncol(Y)

  Yadj <- Y
  if (dim(setup$X)[3] > 0) {
    for (k in seq_len(dim(setup$X)[3])) {
      Yadj <- Yadj - w$beta[k] * setup$X[, , k]
    }
  }

  treated <- colMeans(Yadj[(N0 + 1):N, , drop = FALSE])
  sc <- as.numeric(crossprod(w$omega, Yadj[1:N0, , drop = FALSE]))
  delta <- sum(w$lambda * treated[seq_len(T0)]) - sum(w$lambda * sc[seq_len(T0)])
  synthetic <- sc + delta

  time <- colnames(Y)
  if (is.null(time)) {
    time <- as.character(seq_len(T))
  }
  num <- suppressWarnings(as.numeric(time))
  if (!anyNA(num)) {
    time <- num
  }

  list(
    time = time,
    treated = as.numeric(treated),
    synthetic = synthetic,
    period = ifelse(seq_len(T) <= T0, "pre", "post")
  )
}

#' Synthetic-control counterfactual for a synthdid estimate
#'
#' `predict()` (and the identical `fitted()`) returns the estimated
#' counterfactual outcome for the treated average: the synthetic control path
#' shifted to the treated unit's pre-treatment baseline. `residuals()` returns
#' the observed-minus-counterfactual gap, which is approximately zero over the
#' pre-period and traces the dynamic treatment effect over the post-period.
#'
#' With `interval = "confidence"`, `predict()` returns a per-period band around
#' the counterfactual instead of a bare vector, in the `lm()` style (a matrix
#' with `fit`, `lwr`, `upr`). The band uses the same machinery as
#' [augment.sdid()]: by default conformal intervals (Chernozhukov, Wuthrich &
#' Zhu 2021), calibrated to the pre-period fit and valid for a single treated
#' unit. See [augment.sdid()] for the tidy form (which also returns the
#' treatment-effect band and per-period p-values) and [conformal_diagnostics()]
#' to check calibration.
#'
#' @param object A `sdid`.
#' @param interval `"none"` (default) for the counterfactual vector, or
#'   `"confidence"` for a `fit`/`lwr`/`upr` matrix.
#' @param level Confidence level for the interval.
#' @param method Interval method: `"conformal"` (default), `"bootstrap"`,
#'   `"jackknife"`, or `"placebo"`.
#' @param score Conformal conformity score: `"normalized"` (default),
#'   `"absolute"`, `"signed"`, or `"normalized-signed"` (ignored by the
#'   resampling methods).
#' @param replications Resampling replications (resampling methods only).
#' @param ... Ignored.
#' @return A numeric vector over time (named by period) when
#'   `interval = "none"`; otherwise a matrix with columns `fit`, `lwr`, `upr`
#'   and time row names.
#' @name synthdid_predict
NULL

#' @rdname synthdid_predict
#' @method predict sdid
#' @export
predict.sdid <- function(object, interval = c("none", "confidence"),
                         level = 0.95,
                         method = c("conformal", "bootstrap", "jackknife", "placebo"),
                         score = c("normalized", "absolute", "signed",
                                   "normalized-signed"),
                         replications = 200, ...) {
  interval <- rlang::arg_match(interval)
  p <- sdid_paths(object)
  if (interval == "none") {
    return(rlang::set_names(p$synthetic, p$time))
  }
  method <- rlang::arg_match(method)
  score <- rlang::arg_match(score)
  if (method == "conformal") {
    band <- conformal_band(object, level, score, target = "counterfactual")
    lwr <- band$lower
    upr <- band$upper
  } else {
    se <- pointwise_se(object, method, replications, target = "counterfactual")
    z <- stats::qnorm((1 + level) / 2)
    lwr <- p$synthetic - z * se
    upr <- p$synthetic + z * se
  }
  matrix(
    c(p$synthetic, lwr, upr), ncol = 3,
    dimnames = list(as.character(p$time), c("fit", "lwr", "upr"))
  )
}

#' @rdname synthdid_predict
#' @method fitted sdid
#' @export
fitted.sdid <- function(object, ...) {
  predict(object, ...)
}

#' @rdname synthdid_predict
#' @method residuals sdid
#' @export
residuals.sdid <- function(object, ...) {
  p <- sdid_paths(object)
  rlang::set_names(p$treated - p$synthetic, p$time)
}
