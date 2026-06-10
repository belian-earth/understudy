# Variance parity against the reference synthdid implementation. Resampling
# indices are drawn in R under set.seed, so SEs are reproducible and should
# match upstream to numerical precision. Fixtures hold upstream SEs computed
# under the same seeds (see data-raw/generate_variance_fixtures.R).

vg <- readRDS(test_path("fixtures", "variance_golden.rds"))

test_that("placebo SE matches upstream (single treated unit)", {
  ca <- vg$california
  e <- synthdid_estimate(ca$Y, ca$N0, ca$T0)
  set.seed(ca$seed)
  se <- as.numeric(synthdid_se(e, method = "placebo", replications = ca$replications))
  expect_equal(se, ca$placebo_se, tolerance = 1e-6)
})

test_that("all variance methods match upstream (multi-treated panel)", {
  m <- vg$multi
  e <- synthdid_estimate(m$Y, m$N0, m$T0)

  set.seed(m$seed)
  boot <- as.numeric(synthdid_se(e, method = "bootstrap", replications = m$replications))
  jack <- as.numeric(synthdid_se(e, method = "jackknife"))
  set.seed(m$seed)
  plac <- as.numeric(synthdid_se(e, method = "placebo", replications = m$replications))

  expect_equal(boot, m$bootstrap_se, tolerance = 1e-6)
  expect_equal(jack, m$jackknife_se, tolerance = 1e-6)
  expect_equal(plac, m$placebo_se, tolerance = 1e-6)
})

test_that("variance is invariant to thread count", {
  m <- vg$multi
  e <- synthdid_estimate(m$Y, m$N0, m$T0)
  old <- sdid_get_threads()
  on.exit(sdid_set_threads(old), add = TRUE)

  sdid_set_threads(1)
  set.seed(m$seed)
  s1 <- as.numeric(synthdid_se(e, method = "bootstrap", replications = m$replications))
  sdid_set_threads(4)
  set.seed(m$seed)
  s4 <- as.numeric(synthdid_se(e, method = "bootstrap", replications = m$replications))

  expect_identical(s1, s4)
})

test_that("bootstrap and jackknife warn and return NA with a single treated unit", {
  ca <- vg$california
  e <- synthdid_estimate(ca$Y, ca$N0, ca$T0)
  expect_warning(b <- synthdid_se(e, method = "bootstrap"), "undefined")
  expect_warning(j <- synthdid_se(e, method = "jackknife"), "undefined")
  expect_true(is.na(as.numeric(b)))
  expect_true(is.na(as.numeric(j)))
})

test_that("placebo warns and returns NA when controls do not outnumber treated", {
  m <- vg$multi
  # Flip the layout so there are fewer controls than treated units.
  e <- synthdid_estimate(m$Y, nrow(m$Y) - m$N0, m$T0)
  expect_warning(s <- synthdid_se(e, method = "placebo"), "Placebo")
  expect_true(is.na(as.numeric(s)))
})
