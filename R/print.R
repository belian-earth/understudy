#' Format a synthdid estimate as a one-line string
#'
#' @param x A `synthdid_estimate`.
#' @param digits Digits for the estimate.
#' @param ... Ignored.
#' @return A length-one character string.
#' @method format synthdid_estimate
#' @export
format.synthdid_estimate <- function(x, digits = 4, ...) {
  setup <- attr(x, "setup")
  N0 <- setup$N0
  T0 <- setup$T0
  sprintf(
    "synthdid estimate: %s (N0=%d, T0=%d, N1=%d, T1=%d)",
    format(as.numeric(x), digits = digits),
    N0, T0, nrow(setup$Y) - N0, ncol(setup$Y) - T0
  )
}

#' Print a synthdid estimate
#'
#' Renders the estimate, the study design, the effective (weight-concentration
#' adjusted) sample sizes, and the most influential unit and time weights.
#' Standard errors are not computed here; use [summary()] or
#' [vcov.synthdid_estimate()].
#'
#' @param x A `synthdid_estimate`.
#' @param digits Digits for the estimate.
#' @param top Number of influential unit/time weights to list.
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @method print synthdid_estimate
#' @export
print.synthdid_estimate <- function(x, digits = 4, top = 3, ...) {
  setup <- attr(x, "setup")
  weights <- attr(x, "weights")
  Y <- setup$Y
  N0 <- setup$N0
  T0 <- setup$T0
  N1 <- nrow(Y) - N0
  T1 <- ncol(Y) - T0
  n0.eff <- 1 / sum(weights$omega^2)
  t0.eff <- 1 / sum(weights$lambda^2)
  ncov <- dim(setup$X)[3]

  label <- switch(attr(x, "estimator"),
    synthdid_estimate = "Synthetic diff-in-diff",
    sc_estimate = "Synthetic control",
    did_estimate = "Difference-in-differences",
    "synthdid estimate"
  )

  items <- c(
    "Estimate" = "{.strong {format(as.numeric(x), digits = digits)}}",
    "Treated" = "{N1} unit{?s} × {T1} post-period{?s}",
    "Controls" = "{N0} unit{?s} (effective {round(n0.eff, 1)})",
    "Pre-periods" = "{T0} (effective {round(t0.eff, 1)})"
  )
  if (ncov > 0) {
    items["Covariates"] <- "{ncov} (β = {.val {round(weights$beta, 3)}})"
  }
  inf <- attr(x, "inference")
  if (!is.null(inf) && is.finite(inf$se)) {
    items["Std. error"] <- "{round(inf$se, 3)} ({inf$method}, {inf$replications} reps)"
  }
  items["Top units"] <- top_weights_str(x, "omega", top)
  items["Top periods"] <- top_weights_str(x, "lambda", top)

  # Render through cli, then emit to stdout so the method behaves like a
  # standard print() (capturable via capture.output / expect_output).
  lines <- cli::cli_fmt({
    cli::cli_rule(left = "{.strong {label}}")
    cli::cli_dl(items)
    if (is.null(inf)) {
      cli::cli_text("{.emph Standard errors via {.fn summary} or {.fn vcov}}")
    }
  })
  cat(lines, sep = "\n")
  cat("\n")
  invisible(x)
}

# "Label 0.21, Label 0.13, Label 0.10 (+5 more)" for the top weights.
top_weights_str <- function(x, type, k = 3) {
  w <- attr(x, "weights")[[type]]
  setup <- attr(x, "setup")
  labels <- if (type == "omega") rownames(setup$Y) else colnames(setup$Y)
  if (is.null(labels)) {
    labels <- as.character(seq_along(w))
  }
  nz <- sum(w > 1e-10)
  k <- min(k, max(nz, 1))
  o <- order(w, decreasing = TRUE)[seq_len(k)]
  parts <- sprintf("%s %.2f", labels[o], w[o])
  out <- paste(parts, collapse = ", ")
  if (nz > k) {
    out <- paste0(out, sprintf(" (+%d more)", nz - k))
  }
  out
}
