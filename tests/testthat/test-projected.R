# Projected covariates (Kranz 2022), the package default. No external golden yet
# (needs Stata sdid reference numbers); these are self-consistency checks.

cg <- readRDS(test_path("fixtures", "covariate_golden.rds"))

test_that("projected is the default and matches a manual controls-only projection", {
  e <- sdid(cg$Y, cg$N0, cg$T0, X = cg$X) # default = projected
  expect_equal(attr(e, "opts")$cov_method, "projected")

  # Manual: two-way-FE OLS of outcome on covariates among control units.
  ctrl <- seq_len(cg$N0)
  nt <- ncol(cg$Y)
  dm <- function(M) M - rowMeans(M) - rep(colMeans(M), each = nrow(M)) + mean(M)
  yd <- as.vector(dm(cg$Y[ctrl, ]))
  xd <- vapply(seq_len(dim(cg$X)[3]), function(k) {
    as.vector(dm(matrix(cg$X[ctrl, , k], length(ctrl), nt)))
  }, numeric(length(yd)))
  beta_manual <- as.numeric(qr.solve(xd, yd))
  expect_equal(unname(attr(e, "weights")$beta), beta_manual, tolerance = 1e-10)

  # The estimate equals plain SDID on the residualised outcome.
  Yadj <- cg$Y
  for (k in seq_len(dim(cg$X)[3])) Yadj <- Yadj - beta_manual[k] * cg$X[, , k]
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
