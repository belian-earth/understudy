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
#' Returns a `summary.sdid` object that prints an [stats::summary.lm()]-style
#' report: an `lm`-style coefficient table for the ATT (estimate, standard
#' error, z, p), the study design with effective sample sizes, and the most
#' influential unit and time weights.
#'
#' @param object A `sdid`.
#' @param weight.digits Digits for rounding the weight tables and effective sizes.
#' @param fast If `TRUE`, use the jackknife standard error (faster) instead of
#'   the automatically selected method.
#' @param ... Ignored.
#' @return A `summary.sdid` object: a list with the `estimate`, its standard
#'   error `se`, the influential `controls` and `periods` weight tables, and the
#'   design `dimensions` (treated/control counts and effective,
#'   weight-concentration-adjusted sizes). Prints a formatted report.
#' @method summary sdid
#' @export
summary.sdid <- function(object, weight.digits = 3, fast = FALSE, ...) {
  abort_if_staggered(object, "summary")
  setup <- attr(object, "setup")
  weights <- attr(object, "weights")
  Y <- setup$Y
  N0 <- setup$N0
  T0 <- setup$T0
  method <- if (fast) "jackknife" else select_se_method(object)
  se <- as.numeric(sqrt(stats::vcov(object, method = method)))
  out <- list(
    estimate = as.numeric(object),
    se = se,
    controls = round(synthdid_controls(object, weight.type = "omega"), weight.digits),
    periods = round(synthdid_controls(object, weight.type = "lambda"), weight.digits),
    dimensions = c(
      N1 = nrow(Y) - N0, N0 = N0, N0.effective = round(1 / sum(weights$omega^2), weight.digits),
      T1 = ncol(Y) - T0, T0 = T0, T0.effective = round(1 / sum(weights$lambda^2), weight.digits)
    )
  )
  attr(out, "estimator") <- attr(object, "estimator")
  attr(out, "call") <- attr(object, "call")
  attr(out, "se.method") <- method
  attr(out, "weight.digits") <- weight.digits
  class(out) <- "summary.sdid"
  out
}

# Aligned "name  weight" rows for a single-estimate weight table.
format_weight_table <- function(mat, digits) {
  if (is.null(mat) || nrow(mat) == 0L) {
    return(character(0))
  }
  nm <- format(rownames(mat))
  val <- format(formatC(mat[, 1], format = "f", digits = digits), justify = "right")
  paste0("  ", nm, "  ", val)
}

#' @method print summary.sdid
#' @export
print.summary.sdid <- function(x, digits = 4, ...) {
  estimator <- attr(x, "estimator")
  call <- attr(x, "call")
  se.method <- attr(x, "se.method")
  wdig <- attr(x, "weight.digits")
  label <- switch(estimator,
    sdid = "Synthetic diff-in-differences",
    sc = "Synthetic control",
    did = "Difference-in-differences",
    "synthdid"
  )
  dims <- x$dimensions

  head_lines <- cli::cli_fmt({
    cli::cli_rule(left = "{.strong {label}}")
    if (!is.null(call)) {
      cli::cli_text("{.emph Call} {.code {deparse1(call)}}")
    }
  })

  est <- x$estimate
  se <- x$se
  if (is.finite(se) && se > 0) {
    z <- est / se
    cm <- matrix(
      c(est, se, z, 2 * stats::pnorm(-abs(z))), nrow = 1,
      dimnames = list("ATT", c("Estimate", "Std. Error", "z value", "Pr(>|z|)"))
    )
    coef_lines <- utils::capture.output(
      stats::printCoefmat(cm, digits = digits, has.Pvalue = TRUE,
                          cs.ind = 1:2, tst.ind = 3L)
    )
    note <- sprintf("Std. errors: %s.", se.method)
  } else {
    cm <- matrix(est, nrow = 1, dimnames = list("ATT", "Estimate"))
    coef_lines <- utils::capture.output(stats::printCoefmat(cm, digits = digits))
    note <- "Std. error not defined for this design; use conformal inference (see augment())."
  }

  design_lines <- cli::cli_fmt({
    cli::cli_dl(c(
      "Treated" = "{dims[['N1']]} unit{?s} \u00d7 {dims[['T1']]} post-period{?s}",
      "Controls" = "{dims[['N0']]} (effective {dims[['N0.effective']]})",
      "Pre-periods" = "{dims[['T0']]} (effective {dims[['T0.effective']]})"
    ))
  })

  cat(c(
    head_lines, "",
    "Coefficients:", coef_lines,
    paste0("  ", note), "",
    design_lines, "",
    "Top unit weights (\u03c9):", format_weight_table(x$controls, wdig), "",
    "Top time weights (\u03bb):", format_weight_table(x$periods, wdig)
  ), sep = "\n")
  cat("\n")
  invisible(x)
}
