#' Format a synthdid estimate as a one-line string
#'
#' @param x A `sdid`.
#' @param digits Digits for the estimate.
#' @param ... Ignored.
#' @return A length-one character string.
#' @method format sdid
#' @export
format.sdid <- function(x, digits = 4, ...) {
  setup <- attr(x, "setup")
  if (isTRUE(attr(x, "staggered"))) {
    n_tr <- sum(vapply(attr(x, "blocks"), function(b) b$n_treated, numeric(1)))
    return(sprintf(
      "synthdid estimate (staggered): %s (N0=%d, cohorts=%d, N1=%d)",
      format(as.numeric(x), digits = digits),
      setup$N0, length(setup$cohorts), n_tr
    ))
  }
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
#' [vcov.sdid()].
#'
#' @param x A `sdid`.
#' @param digits Digits for the estimate.
#' @param top Number of influential unit/time weights to list.
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @method print sdid
#' @export
print.sdid <- function(x, digits = 4, top = 3, ...) {
  if (isTRUE(attr(x, "staggered"))) {
    return(print_staggered(x, digits))
  }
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
    sdid = "Synthetic diff-in-diff",
    sc = "Synthetic control",
    did = "Difference-in-differences",
    "synthdid estimate"
  )

  items <- c(
    "Estimate" = "{.strong {format(as.numeric(x), digits = digits)}}",
    "Treated" = "{N1} unit{?s} \u00d7 {T1} post-period{?s}",
    "Controls" = "{N0} unit{?s} (effective {round(n0.eff, 1)})",
    "Pre-periods" = "{T0} (effective {round(t0.eff, 1)})"
  )
  if (ncov > 0) {
    items["Covariates"] <- "{ncov} (\u03b2 = {.val {round(weights$beta, 3)}})"
  }
  inf <- attr(x, "inference")
  if (!is.null(inf) && is.finite(inf$se)) {
    items["Std. error"] <- "{round(inf$se, 3)} ({inf$method}, {inf$replications} reps)"
  }
  items["Top units"] <- top_weights_str(x, "omega", top)
  items["Top periods"] <- top_weights_str(x, "lambda", top)

  # Render through cli, then emit to stdout so the method behaves like a
  # standard print() (capturable via capture.output / expect_output).
  cl <- attr(x, "call")
  lines <- cli::cli_fmt({
    cli::cli_rule(left = "{.strong {label}}")
    if (!is.null(cl)) {
      cli::cli_text("{.emph Call} {.code {deparse1(cl)}}")
    }
    cli::cli_dl(items)
    if (is.null(inf)) {
      cli::cli_text("{.emph Standard errors via {.fn summary} or {.fn vcov}}")
    }
  })
  cat(lines, sep = "\n")
  cat("\n")
  invisible(x)
}

# Rich print for a staggered-adoption fit: the overall ATT plus a per-cohort
# breakdown (adoption time, treated count, aggregation weight, cohort effect).
print_staggered <- function(x, digits = 4) {
  setup <- attr(x, "setup")
  tab <- staggered_table(x)
  n_tr <- sum(tab$n_treated)
  label <- switch(attr(x, "estimator"),
    sdid = "Synthetic diff-in-diff",
    sc = "Synthetic control",
    did = "Difference-in-differences",
    "synthdid estimate"
  )
  cl <- attr(x, "call")
  lines <- cli::cli_fmt({
    cli::cli_rule(left = "{.strong {label}} {.emph (staggered)}")
    if (!is.null(cl)) {
      cli::cli_text("{.emph Call} {.code {deparse1(cl)}}")
    }
    items <- c(
      "Estimate (ATT)" = "{.strong {format(as.numeric(x), digits = digits)}}",
      "Cohorts" = "{nrow(tab)} adoption time{?s}, {n_tr} treated unit{?s}, {setup$N0} control{?s}"
    )
    inf <- attr(x, "inference")
    if (!is.null(inf) && is.finite(inf$se)) {
      items["Std. error"] <- "{round(inf$se, 3)} ({inf$method}, {inf$replications} reps)"
    }
    cli::cli_dl(items)
    cli::cli_text("")
    for (i in seq_len(nrow(tab))) {
      cli::cli_text(
        "  {tab$adoption[i]}: att {sprintf('%.4g', tab$estimate[i])} \\
         {.emph (n={tab$n_treated[i]}, weight={sprintf('%.2f', tab$weight[i])})}"
      )
    }
    if (is.null(inf)) {
      cli::cli_text("{.emph Standard errors via {.fn vcov} (bootstrap/jackknife).}")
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
