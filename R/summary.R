#' Influential synthetic-control weights
#'
#' Returns a table of the units (or time periods) with the largest weights,
#' sorted by weight and truncated to those that carry most of the mass.
#'
#' @param estimates A `sdid`, or a list of them.
#' @param sort.by Index of the estimate to sort by. Default 1.
#' @param mass Keep rows until their cumulative weight reaches `mass`. Default 0.9.
#' @param weight.type `"omega"` for unit weights, `"lambda"` for time weights.
#' @return A matrix of weights with one column per estimate, row names taken
#'   from the unit or time labels of `Y`.
#' @keywords internal
#' @noRd
synthdid_controls <- function(estimates, sort.by = 1, mass = 0.9,
                              weight.type = c("omega", "lambda")) {
  weight.type <- rlang::arg_match(weight.type)
  if (inherits(estimates, "sdid")) {
    estimates <- list(estimates)
  }
  if (is.null(names(estimates))) {
    names(estimates) <- sprintf("estimate %d", seq_along(estimates))
  }
  weights <- do.call(cbind, lapply(estimates, function(est) attr(est, "weights")[[weight.type]]))
  if (is.null(dim(weights))) {
    dim(weights) <- c(length(weights), 1)
  }

  Y <- attr(estimates[[1]], "setup")$Y
  o <- rev(order(weights[, sort.by]))
  tab <- weights[o, , drop = FALSE]
  labels <- if (weight.type == "omega") rownames(Y) else colnames(Y)
  rownames(tab) <- if (!is.null(labels)) labels[o] else as.character(o)
  colnames(tab) <- names(estimates)

  tab.len <- max(apply(tab, 2, function(col) {
    Position(function(x) x >= mass, cumsum(col), nomatch = nrow(tab))
  }))
  tab[seq_len(tab.len), , drop = FALSE]
}

#' Summarize a synthdid estimate
#'
#' @param object A `sdid`.
#' @param weight.digits Digits for rounding the weight tables and effective sizes.
#' @param fast If `TRUE`, use the jackknife standard error (faster) instead of
#'   the bootstrap.
#' @param ... Ignored.
#' @return A list with the `estimate`, its standard error `se`, the influential
#'   `controls` and `periods` weight tables, and the design `dimensions`
#'   (treated/control counts and effective, weight-concentration-adjusted sizes).
#' @method summary sdid
#' @export
summary.sdid <- function(object, weight.digits = 3, fast = FALSE, ...) {
  abort_if_staggered(object, "summary")
  setup <- attr(object, "setup")
  weights <- attr(object, "weights")
  Y <- setup$Y
  N0 <- setup$N0
  T0 <- setup$T0
  se <- as.numeric(sqrt(stats::vcov(object, method = if (fast) "jackknife" else NULL)))
  list(
    estimate = as.numeric(object),
    se = se,
    controls = round(synthdid_controls(object, weight.type = "omega"), weight.digits),
    periods = round(synthdid_controls(object, weight.type = "lambda"), weight.digits),
    dimensions = c(
      N1 = nrow(Y) - N0, N0 = N0, N0.effective = round(1 / sum(weights$omega^2), weight.digits),
      T1 = ncol(Y) - T0, T0 = T0, T0.effective = round(1 / sum(weights$lambda^2), weight.digits)
    )
  )
}
