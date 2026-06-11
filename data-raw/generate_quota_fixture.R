# Staggered-adoption parity fixture: the parliamentary gender-quota panel used
# by Clarke, Pailanir, Athey & Imbens (2023, IZA DP 15907) to illustrate the
# Stata `sdid` command. Source: https://www.damianclarke.net/stata/quota_example.dta
# (a balanced subset of Bhalotra et al. 2022). womparl = women in parliament (%),
# quota = parliamentary gender quota (absorbing), lngdp = log GDP per capita.
#
# The paper reports these (deterministic, RNG-independent) values, which
# test-stata-parity.R checks our implementation against:
#   - overall staggered ATT             = 8.03410
#   - per-cohort tau (e(tau)):
#       2000  8.388868   2002  6.967746   2003 13.95226   2005 -3.450543
#       2010  2.749036   2012 21.76272    2013 -0.8203235
#   - covariate (lngdp) optimized ATT   = 8.05150   (Z-standardised in Stata)
#   - covariate (lngdp) projected ATT   = 8.05927
# (Bootstrap/placebo SEs depend on Stata's RNG and are not reproducible here.)

dta <- "data-raw/quota_example.dta" # download from the URL above if absent
quota <- as.data.frame(haven::read_dta(dta))[, c("country", "year", "womparl", "quota", "lngdp")]
quota$country <- as.character(quota$country)
saveRDS(quota, "tests/testthat/fixtures/quota.rds", compress = "xz")
