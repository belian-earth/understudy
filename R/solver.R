#' Frank-Wolfe synthetic-control weight solver
#'
#' Thin R wrapper over the Rust kernel [sc_weight_fw_rs()]. Solves for weights
#' on the unit simplex minimising `||A x - b||^2 / N0 + zeta^2 ||x||^2`, where
#' `A` is the leading `T0` columns of `Y` and `b` is its final column. The
#' uniform default initialisation is supplied here so the kernel always receives
#' an explicit starting vector.
#'
#' @param Y Numeric matrix, `N0 x (T0 + 1)`. The final column is the target.
#' @param zeta Regularisation level.
#' @param intercept Logical; demean columns of `Y` before solving.
#' @param lambda Optional starting weights (length `T0`); defaults to uniform.
#' @param min.decrease Stop when the objective improves by less than this squared.
#' @param max.iter Maximum Frank-Wolfe iterations.
#' @return A list with `lambda` (weights) and `vals` (objective trajectory).
#' @keywords internal
#' @noRd
sc_weight_fw <- function(Y, zeta, intercept = TRUE, lambda = NULL,
                         min.decrease = 1e-3, max.iter = 1000) {
  T0 <- ncol(Y) - 1
  if (is.null(lambda)) {
    lambda <- rep(1 / T0, T0)
  }
  storage.mode(Y) <- "double"
  sc_weight_fw_rs(Y, zeta, intercept, as.double(lambda), min.decrease, as.integer(max.iter))
}

# Zero weights at or below a quarter of the maximum, then renormalise.
# Port of synthdid's `sparsify_function`.
sparsify_function <- function(v) {
  v[v <= max(v) / 4] <- 0
  v / sum(v)
}
