#' Plot a synthdid estimate
#'
#' Two views, selected by `type`:
#' \describe{
#'   \item{`"trajectory"` (default)}{the observed treated average against the
#'     synthetic-control counterfactual over time, with a marker at treatment
#'     onset. The counterfactual is the DiD-aligned synthetic control (see
#'     [predict.synthdid_estimate()]), so the lines track over the pre-period
#'     and the post-period gap is the estimated effect.}
#'   \item{`"weights"`}{the non-zero unit weights, largest first.}
#' }
#'
#' Trajectory lines are drawn with \pkg{tinyplot} (base graphics under the
#' hood), so you can annotate the result with base calls.
#'
#' @param x A `synthdid_estimate`.
#' @param type `"trajectory"` or `"weights"`.
#' @param top For `type = "weights"`, the maximum number of units to show.
#' @param ... Passed to the underlying plot call.
#' @return `x`, invisibly.
#' @method plot synthdid_estimate
#' @export
plot.synthdid_estimate <- function(x, type = c("trajectory", "weights"), top = 20, ...) {
  type <- match.arg(type)
  switch(type,
    trajectory = plot_trajectory(x, ...),
    weights = plot_weights(x, top = top, ...)
  )
  invisible(x)
}

plot_trajectory <- function(x, ...) {
  p <- sdid_paths(x)
  T0 <- attr(x, "setup")$T0
  label <- switch(attr(x, "estimator"),
    synthdid_estimate = "Synthetic diff-in-diff",
    sc_estimate = "Synthetic control",
    did_estimate = "Difference-in-differences",
    "synthdid"
  )
  df <- data.frame(
    time = rep(p$time, 2L),
    outcome = c(p$treated, p$synthetic),
    series = factor(
      rep(c("Treated", "Synthetic control"), each = length(p$time)),
      levels = c("Treated", "Synthetic control")
    )
  )
  tinyplot::tinyplot(
    outcome ~ time | series, data = df, type = "l",
    main = sprintf("%s: att = %.4g", label, as.numeric(x)),
    ylab = "Outcome", ...
  )
  if (is.numeric(p$time) && T0 >= 1L && T0 < length(p$time)) {
    graphics::abline(v = mean(p$time[c(T0, T0 + 1L)]), lty = 3, col = "grey50")
  }
  invisible(x)
}

plot_weights <- function(x, top = 20, ...) {
  setup <- attr(x, "setup")
  omega <- attr(x, "weights")$omega
  labels <- rownames(setup$Y)[seq_len(setup$N0)]
  if (is.null(labels)) {
    labels <- as.character(seq_len(setup$N0))
  }
  keep <- order(omega, decreasing = TRUE)[seq_len(min(top, sum(omega > 1e-10)))]
  graphics::barplot(
    rev(omega[keep]),
    names.arg = rev(labels[keep]),
    horiz = TRUE, las = 1, xlab = "weight",
    main = "Unit weights (omega)", ...
  )
  invisible(x)
}
