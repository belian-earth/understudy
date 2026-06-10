#' Extract the treatment-effect estimate
#'
#' @param object A `synthdid_estimate`.
#' @param ... Ignored.
#' @return A named numeric vector of length one (`att`).
#' @method coef synthdid_estimate
#' @export
coef.synthdid_estimate <- function(object, ...) {
  stats::setNames(as.numeric(object), "att")
}

#' Fitted synthdid weights
#'
#' @param object A `synthdid_estimate`.
#' @param ... Ignored.
#' @return The list of fitted weights (`omega`, `lambda`, `beta`).
#' @method weights synthdid_estimate
#' @export
weights.synthdid_estimate <- function(object, ...) {
  attr(object, "weights")
}

#' Unit, time, and covariate weights
#'
#' Accessors for the fitted weight vectors: `omega` (unit weights), `lambda`
#' (time weights), and `betas` (covariate coefficients; named to avoid masking
#' [base::beta()]).
#'
#' @param x A `synthdid_estimate`.
#' @return A numeric vector.
#' @name synthdid_weights
#' @examples
#' e <- synthdid_estimate(panel_matrices(california_prop99)$Y, 38, 19)
#' head(omega(e))
#' lambda(e)
NULL

#' @rdname synthdid_weights
#' @export
omega <- function(x) attr(x, "weights")$omega

#' @rdname synthdid_weights
#' @export
lambda <- function(x) attr(x, "weights")$lambda

#' @rdname synthdid_weights
#' @export
betas <- function(x) attr(x, "weights")$beta
