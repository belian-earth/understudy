#' California Proposition 99 tobacco sales panel
#'
#' Annual per-capita cigarette consumption (packs) for 39 US states from 1970
#' to 2000, used as the canonical worked example for synthetic control and
#' synthetic difference-in-differences. California adopted Proposition 99 in
#' 1989; all other states are untreated controls.
#'
#' @format A data frame with 1209 rows and 4 columns:
#' \describe{
#'   \item{State}{State name.}
#'   \item{Year}{Calendar year (1970-2000).}
#'   \item{PacksPerCapita}{Per-capita cigarette sales, in packs.}
#'   \item{treated}{Treatment indicator (1 for California from 1989, else 0).}
#' }
#' @source Abadie, Diamond and Hainmueller (2010), "Synthetic Control Methods
#'   for Comparative Case Studies." Distributed with the reference `synthdid`
#'   package and reproduced here for cross-validation.
#' @examples
#' setup <- panel_matrices(california_prop99)
#' synthdid_estimate(setup$Y, setup$N0, setup$T0)
"california_prop99"
