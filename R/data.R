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
#' sdid(setup$Y, setup$N0, setup$T0)
"california_prop99"

#' Parliamentary gender quotas panel (staggered adoption)
#'
#' A country-by-year panel for 119 countries from 1990 to 2015, used to
#' illustrate staggered-adoption synthetic difference-in-differences. Countries
#' adopt a reserved-seat parliamentary gender quota in different years (2000,
#' 2002, 2003, 2005, 2010, 2012, and 2013), so this is a staggered design with
#' seven adoption cohorts and never-treated controls.
#'
#' @format A data frame with 3094 rows and 6 columns:
#' \describe{
#'   \item{country}{Country name.}
#'   \item{year}{Calendar year (1990-2015).}
#'   \item{quota}{Treatment indicator (1 once the country has a quota, else 0;
#'     absorbing).}
#'   \item{womparl}{Women in parliament, percentage of seats.}
#'   \item{lnmmrt}{Log maternal mortality ratio (a second outcome).}
#'   \item{lngdp}{Log GDP per capita (a time-varying covariate; missing for a
#'     few countries).}
#' }
#' @source Bhalotra, Clarke, Gomes and Venkataramani (2022), "Maternal Mortality
#'   and Women's Political Power." A balanced subset distributed with the Stata
#'   `sdid` command (Clarke, Pailanir, Athey and Imbens 2023) and reproduced here
#'   for cross-validation and illustration.
#' @examples
#' fit <- sdid(gender_quota, outcome = womparl, unit = country,
#'             time = year, treatment = quota)
#' event_study(fit)
"gender_quota"
