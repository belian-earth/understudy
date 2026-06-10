#' Synthetic difference-in-differences from a long panel
#'
#' A dataframe-first front end to [synthdid_estimate()]. Given a balanced long
#' panel, reshape it (via [panel_matrices()]) and estimate in one call. Columns
#' are referred to lazily: bare names, strings, or positions all work.
#'
#' @param data A data frame in long form (one row per unit-time).
#' @param outcome,unit,time,treatment Column references (bare names, strings, or
#'   integer positions). Default to columns 3, 1, 2, 4 respectively.
#' @param covariates Optional time-varying covariates, as a vector of bare names
#'   (`c(price, income)`) or of strings (`c("price", "income")`); all of one
#'   kind, not a mix.
#' @param ... Passed to [synthdid_estimate()] (e.g. `zeta.omega`, `max.iter`,
#'   `weights`).
#' @return A `synthdid_estimate` object, exactly as [synthdid_estimate()].
#' @seealso [synthdid_estimate()] for the matrix interface, [panel_matrices()].
#' @export
#' @examples
#' sdid(california_prop99, outcome = PacksPerCapita, unit = State,
#'      time = Year, treatment = treated)
sdid <- function(data, outcome = 3, unit = 1, time = 2, treatment = 4,
                 covariates = NULL, ...) {
  if (!is.data.frame(data)) {
    cli::cli_abort("{.arg data} must be a data frame.")
  }
  setup <- panel_matrices(
    data,
    unit = {{ unit }}, time = {{ time }}, outcome = {{ outcome }},
    treatment = {{ treatment }}, covariates = {{ covariates }}
  )
  synthdid_estimate(setup$Y, setup$N0, setup$T0, X = setup$X, ...)
}
