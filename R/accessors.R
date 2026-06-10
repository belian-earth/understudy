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
