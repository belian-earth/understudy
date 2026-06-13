#' Extract the treatment-effect estimate
#'
#' @param object A `sdid`.
#' @param ... Ignored.
#' @return A named numeric vector of length one (`att`).
#' @method coef sdid
#' @export
coef.sdid <- function(object, ...) {
  rlang::set_names(as.numeric(object), "att")
}

#' Fitted synthdid weights
#'
#' @param object A `sdid`.
#' @param ... Ignored.
#' @return The list of fitted weights (`omega`, `lambda`, `beta`).
#' @method weights sdid
#' @export
weights.sdid <- function(object, ...) {
  abort_if_staggered(object, "weights")
  attr(object, "weights")
}

#' Noise scale of a synthdid fit
#'
#' The residual scale of the fit, in the [stats::sigma()] sense: the standard
#' deviation of the pre-treatment gap (treated minus synthetic control), where
#' under the design no treatment effect is present. This is the noise scale that
#' [power_analysis()] builds on, and a compact summary of pre-treatment fit
#' alongside the `rmse.pre` reported by [glance()].
#'
#' @param object A single-block `sdid`.
#' @param ... Ignored.
#' @return A single numeric value.
#' @method sigma sdid
#' @export
sigma.sdid <- function(object, ...) {
  p <- sdid_paths(object, "sigma") # handles covariates; aborts on staggered
  stats::sd((p$treated - p$synthetic)[p$period == "pre"])
}

#' Number of observations in a synthdid fit
#'
#' The number of panel observations the fit consumes: units times periods
#' (`N * T`), following the [stats::nobs()] convention of the count of data
#' points used. For the treated post-treatment count the effect is averaged
#' over, see `n.treated * n.post` from [glance()].
#'
#' @param object A `sdid`.
#' @param ... Ignored.
#' @return A single integer.
#' @method nobs sdid
#' @export
nobs.sdid <- function(object, ...) {
  Y <- attr(object, "setup")$Y
  as.integer(nrow(Y) * ncol(Y))
}

#' Unit, time, and covariate weights
#'
#' Accessors for the fitted weight vectors: `omega` (unit weights), `lambda`
#' (time weights), and `betas` (covariate coefficients; named to avoid masking
#' [base::beta()]).
#'
#' @param x A `sdid`.
#' @return A numeric vector.
#' @name synthdid_weights
#' @examples
#' e <- sdid(panel_matrices(california_prop99)$Y, 38, 19)
#' head(omega(e))
#' lambda(e)
NULL

#' @rdname synthdid_weights
#' @export
omega <- function(x) {
  abort_if_staggered(x, "omega")
  attr(x, "weights")$omega
}

#' @rdname synthdid_weights
#' @export
lambda <- function(x) {
  abort_if_staggered(x, "lambda")
  attr(x, "weights")$lambda
}

#' @rdname synthdid_weights
#' @export
betas <- function(x) {
  abort_if_staggered(x, "betas")
  attr(x, "weights")$beta
}
