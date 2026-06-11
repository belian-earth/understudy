# Projected covariates (Kranz 2022), the package default. No external golden yet
# (needs Stata sdid reference numbers); these are self-consistency checks.

cg <- readRDS(test_path("fixtures", "covariate_golden.rds"))

test_that("projected is the default and matches a manual W=0 TWFE projection", {
  e <- sdid(cg$Y, cg$N0, cg$T0, X = cg$X) # default = projected
  expect_equal(attr(e, "opts")$cov_method, "projected")

  # Manual: TWFE OLS of outcome on covariates over the not-yet-treated cells
  # (controls in every period plus treated units' pre-periods), via lm().
  unit <- as.vector(row(cg$Y))
  time <- as.vector(col(cg$Y))
  w0 <- !((unit > cg$N0) & (time > cg$T0))
  d <- data.frame(
    y = as.vector(cg$Y)[w0],
    x1 = as.vector(cg$X[, , 1])[w0], x2 = as.vector(cg$X[, , 2])[w0],
    u = factor(unit[w0]), t = factor(time[w0])
  )
  beta_manual <- unname(stats::coef(stats::lm(y ~ x1 + x2 + u + t, d))[c("x1", "x2")])
  expect_equal(unname(attr(e, "weights")$beta), beta_manual, tolerance = 1e-8)

  # The estimate equals plain SDID on the residualised outcome (using the fit's
  # own beta, so this is robust to how beta is computed).
  beta <- attr(e, "weights")$beta
  Yadj <- cg$Y
  for (k in seq_len(dim(cg$X)[3])) Yadj <- Yadj - beta[k] * cg$X[, , k]
  e_plain <- sdid(Yadj, cg$N0, cg$T0)
  expect_equal(as.numeric(e), as.numeric(e_plain), tolerance = 1e-10)
})

test_that("projected differs from optimized and supports conformal + vcov", {
  ep <- sdid(cg$Y, cg$N0, cg$T0, X = cg$X) # projected
  eo <- sdid(cg$Y, cg$N0, cg$T0, X = cg$X, cov_method = "optimized")
  expect_false(isTRUE(all.equal(as.numeric(ep), as.numeric(eo))))

  # Conformal intervals work with covariates under projection.
  a <- suppressWarnings(augment(ep, conf.int = TRUE))
  expect_true(all(c(".conf.low", ".conf.high", ".p.value") %in% names(a)))

  # Scalar variance works through the projected refit path.
  set.seed(1)
  v <- as.numeric(vcov(ep, method = "jackknife"))
  expect_true(is.finite(v) && v >= 0)
})
