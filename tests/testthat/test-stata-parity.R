# Cross-implementation parity against the Stata `sdid` command, using the
# deterministic (RNG-independent) numbers reported by Clarke, Pailanir, Athey &
# Imbens (2023, IZA DP 15907). Bootstrap/placebo SEs depend on Stata's RNG and
# are not reproducible, so only point estimates / per-cohort effects are checked.

test_that("block: California Prop 99 ATT matches Stata sdid", {
  e <- sdid(california_prop99, outcome = PacksPerCapita, unit = State,
            time = Year, treatment = treated)
  expect_equal(as.numeric(e), -15.60383, tolerance = 1e-5) # paper: -15.60383
})

test_that("staggered: gender-quota ATT and per-cohort effects match Stata sdid", {
  quota <- readRDS(test_path("fixtures", "quota.rds"))
  fit <- suppressMessages(
    sdid(quota, outcome = womparl, unit = country, time = year, treatment = quota)
  )
  expect_equal(as.numeric(fit), 8.03410, tolerance = 1e-4) # paper e(ATT)

  # Per-cohort tau from the paper's e(tau), keyed by adoption year.
  golden <- c(
    "2000" = 8.388868, "2002" = 6.967746, "2003" = 13.95226,
    "2005" = -3.450543, "2010" = 2.749036, "2012" = 21.76272,
    "2013" = -0.8203235
  )
  tab <- understudy:::staggered_table(fit)
  got <- stats::setNames(tab$estimate, tab$adoption)
  expect_equal(got[names(golden)], golden, tolerance = 1e-4)
})

test_that("staggered projected covariates match Kranz's xsynthdid", {
  quota <- readRDS(test_path("fixtures", "quota.rds"))
  quota <- quota[!is.na(quota$lngdp), ]
  fit <- suppressMessages(
    sdid(quota, outcome = womparl, unit = country, time = year,
         treatment = quota, covariates = lngdp) # projected (default)
  )
  # 8.05289 reproduces xsynthdid::adjust.outcome.for.x exactly (one global beta
  # over not-yet-treated cells). Stata sdid reports 8.05927 for projected, a
  # small Stata-side implementation difference.
  expect_equal(as.numeric(fit), 8.05289, tolerance = 1e-4)
})
