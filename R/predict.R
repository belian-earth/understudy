# Treated and synthetic-control trajectories underlying predict/fitted/
# residuals/augment. The synthetic control is shifted by the DiD baseline (the
# lambda-weighted pre-period gap) so it is the proper counterfactual for the
# treated average: aligned in the pre-period, with the post-period gap being the
# dynamic treatment effect.
sdid_paths <- function(object) {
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
#' @param object A `synthdid_estimate`.
#' @param ... Ignored.
#' @return A numeric vector over time, named by period.
#' @name synthdid_predict
NULL

#' @rdname synthdid_predict
#' @method predict synthdid_estimate
#' @export
predict.synthdid_estimate <- function(object, ...) {
  p <- sdid_paths(object)
  stats::setNames(p$synthetic, p$time)
}

#' @rdname synthdid_predict
#' @method fitted synthdid_estimate
#' @export
fitted.synthdid_estimate <- function(object, ...) {
  predict(object)
}

#' @rdname synthdid_predict
#' @method residuals synthdid_estimate
#' @export
residuals.synthdid_estimate <- function(object, ...) {
  p <- sdid_paths(object)
  stats::setNames(p$treated - p$synthetic, p$time)
}
