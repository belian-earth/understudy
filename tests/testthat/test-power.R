# Design diagnostics: power_analysis() (MDE) and balance() (SMD).

test_that("power_analysis returns an MDE curve that shrinks with horizon", {
  s <- panel_matrices(california_prop99)
  e <- sdid(s$Y, s$N0, s$T0)

  pa <- power_analysis(e)
  expect_s3_class(pa, "power_analysis")
  expect_named(pa, c("horizon", "se", "mde", "mde.percent", "power"))
  expect_equal(nrow(pa), ncol(s$Y) - s$T0) # one row per post period
  expect_true(all(pa$mde > 0))
  # more post periods -> tighter SE and smaller detectable effect
  expect_lt(pa$mde[nrow(pa)], pa$mde[1])
  expect_lt(pa$se[nrow(pa)], pa$se[1])
  # power is a probability and rises with horizon for a real effect
  expect_true(all(pa$power >= 0 & pa$power <= 1))

  expect_true(is.finite(attr(pa, "sigma")) && attr(pa, "sigma") > 0)
  expect_true(attr(pa, "rho") >= -0.99 && attr(pa, "rho") <= 0.99)

  # MDE = (z_a + z_p) * se by construction
  z <- stats::qnorm(0.975) + stats::qnorm(0.80)
  expect_equal(pa$mde, z * pa$se)

  expect_output(print(pa), "horizon")
})

test_that("power_analysis honours custom horizons and is staggered-aware", {
  s <- panel_matrices(california_prop99)
  e <- sdid(s$Y, s$N0, s$T0)
  pa <- power_analysis(e, horizons = c(1, 5, 10))
  expect_equal(pa$horizon, c(1L, 5L, 10L))

  g <- sdid(gender_quota, outcome = "womparl", unit = "country",
            time = "year", treatment = "quota")
  expect_error(power_analysis(g), "staggered")
})

test_that("sigma and nobs are base-generic accessors for the fit", {
  s <- panel_matrices(california_prop99)
  e <- sdid(s$Y, s$N0, s$T0)

  # sigma = pre-period gap SD = the noise scale power_analysis is built on
  expect_equal(sigma(e), attr(power_analysis(e), "sigma"))
  expect_equal(unname(sigma(e)), glance(e)$rmse.pre, tolerance = 0.2) # same ballpark

  expect_identical(nobs(e), as.integer(nrow(s$Y) * ncol(s$Y)))

  g <- sdid(gender_quota, outcome = "womparl", unit = "country",
            time = "year", treatment = "quota")
  expect_error(sigma(g), "staggered") # noise scale is single-block
  expect_true(nobs(g) > 0) # but nobs is defined for any panel
})

test_that("balance reports SMDs between treated and synthetic", {
  s <- panel_matrices(california_prop99)
  e <- sdid(s$Y, s$N0, s$T0)

  b <- balance(e)
  expect_s3_class(b, "sdid_balance")
  expect_named(b, c("variable", "treated", "control", "smd"))
  expect_true("outcome (pre)" %in% b$variable)
  expect_true(all(is.finite(b$smd)))
  expect_equal(attr(b, "smd.abs.max"), max(abs(b$smd)))
  expect_output(print(b), "variable")
})

test_that("balance lists each covariate", {
  s <- panel_matrices(california_prop99)
  set.seed(1)
  X <- array(stats::rnorm(prod(dim(s$Y))), c(dim(s$Y), 1),
             dimnames = list(NULL, NULL, "noise"))
  e <- sdid(s$Y, s$N0, s$T0, X = X)
  b <- balance(e)
  expect_true(all(c("outcome (pre)", "noise") %in% b$variable))
})
