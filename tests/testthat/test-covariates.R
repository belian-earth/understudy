# Covariate-adjusted estimate parity against the reference implementation.
# Fixture from data-raw/generate_covariate_fixture.R.

cg <- readRDS(test_path("fixtures", "covariate_golden.rds"))

test_that("covariate-adjusted synthdid_estimate matches upstream", {
  e <- synthdid_estimate(cg$Y, cg$N0, cg$T0, X = cg$X)
  w <- attr(e, "weights")
  expect_equal(as.numeric(e), cg$estimate, tolerance = 1e-6)
  expect_equal(w$beta, cg$beta, tolerance = 1e-6)
  expect_equal(w$lambda, cg$lambda, tolerance = 1e-6)
  expect_equal(w$omega, cg$omega, tolerance = 1e-6)
})

test_that("a single covariate may be supplied as a matrix", {
  e2 <- synthdid_estimate(cg$Y, cg$N0, cg$T0, X = cg$X[, , 1])
  expect_length(attr(e2, "weights")$beta, 1)
  expect_s3_class(e2, "synthdid_estimate")
})

test_that("variance with covariates matches upstream (all methods)", {
  e <- synthdid_estimate(cg$Y, cg$N0, cg$T0, X = cg$X, max.iter = cg$var_max_iter)
  set.seed(cg$seed)
  boot <- as.numeric(synthdid_se(e, method = "bootstrap", replications = cg$replications))
  jack <- as.numeric(synthdid_se(e, method = "jackknife"))
  set.seed(cg$seed)
  plac <- as.numeric(synthdid_se(e, method = "placebo", replications = cg$replications))
  expect_equal(boot, cg$bootstrap_se, tolerance = 1e-6)
  expect_equal(jack, cg$jackknife_se, tolerance = 1e-6)
  expect_equal(plac, cg$placebo_se, tolerance = 1e-6)
})

test_that("covariate variance is thread-invariant", {
  e <- synthdid_estimate(cg$Y, cg$N0, cg$T0, X = cg$X, max.iter = cg$var_max_iter)
  old <- sdid_get_threads()
  on.exit(sdid_set_threads(old), add = TRUE)
  sdid_set_threads(1)
  set.seed(cg$seed)
  s1 <- as.numeric(synthdid_se(e, method = "bootstrap", replications = cg$replications))
  sdid_set_threads(4)
  set.seed(cg$seed)
  s4 <- as.numeric(synthdid_se(e, method = "bootstrap", replications = cg$replications))
  expect_identical(s1, s4)
})
