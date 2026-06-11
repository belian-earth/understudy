# Covariate-adjusted estimate parity against the reference implementation.
# Fixture from data-raw/generate_covariate_fixture.R. The R synthdid reference
# uses the "optimized" covariate method, so these are pinned to it (the package
# default is now "projected"; see test-projected.R).

cg <- readRDS(test_path("fixtures", "covariate_golden.rds"))

test_that("covariate-adjusted sdid matches upstream", {
  e <- sdid(cg$Y, cg$N0, cg$T0, X = cg$X, cov_method = "optimized")
  w <- attr(e, "weights")
  expect_equal(as.numeric(e), cg$estimate, tolerance = 1e-6)
  expect_equal(w$beta, cg$beta, tolerance = 1e-6)
  expect_equal(w$lambda, cg$lambda, tolerance = 1e-6)
  expect_equal(w$omega, cg$omega, tolerance = 1e-6)
})

test_that("a single covariate may be supplied as a matrix", {
  e2 <- sdid(cg$Y, cg$N0, cg$T0, X = cg$X[, , 1], cov_method = "optimized")
  expect_length(attr(e2, "weights")$beta, 1)
  expect_s3_class(e2, "sdid")
})

test_that("variance with covariates matches upstream (all methods)", {
  e <- sdid(cg$Y, cg$N0, cg$T0, X = cg$X, max.iter = cg$var_max_iter,
            cov_method = "optimized")
  set.seed(cg$seed)
  boot <- as.numeric(sqrt(vcov(e, method = "bootstrap", replications = cg$replications)))
  jack <- as.numeric(sqrt(vcov(e, method = "jackknife")))
  set.seed(cg$seed)
  plac <- as.numeric(sqrt(vcov(e, method = "placebo", replications = cg$replications)))
  expect_equal(boot, cg$bootstrap_se, tolerance = 1e-6)
  expect_equal(jack, cg$jackknife_se, tolerance = 1e-6)
  expect_equal(plac, cg$placebo_se, tolerance = 1e-6)
})

test_that("covariate variance is thread-invariant", {
  e <- sdid(cg$Y, cg$N0, cg$T0, X = cg$X, max.iter = cg$var_max_iter,
            cov_method = "optimized")
  old <- sdid_threads()
  on.exit(sdid_threads(old), add = TRUE)
  sdid_threads(1)
  set.seed(cg$seed)
  s1 <- as.numeric(sqrt(vcov(e, method = "bootstrap", replications = cg$replications)))
  sdid_threads(4)
  set.seed(cg$seed)
  s4 <- as.numeric(sqrt(vcov(e, method = "bootstrap", replications = cg$replications)))
  expect_identical(s1, s4)
})
