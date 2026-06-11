# Accessors, base generics (coef/vcov/confint), and broom methods.

test_that("accessors return the estimate and weights", {
  s <- panel_matrices(california_prop99)
  e <- sdid(s$Y, s$N0, s$T0)
  expect_named(coef(e), "att")
  expect_equal(unname(coef(e)), as.numeric(e))
  expect_length(omega(e), s$N0)
  expect_length(lambda(e), s$T0)
  expect_length(betas(e), 0)
  expect_equal(weights(e)$omega, omega(e))
})

test_that("vcov auto-selects, names 'att', and warns to NA when undefined", {
  s <- panel_matrices(california_prop99)
  e <- sdid(s$Y, s$N0, s$T0)
  set.seed(1)
  v <- vcov(e) # single treated -> auto placebo
  expect_equal(dim(v), c(1L, 1L))
  expect_equal(dimnames(v), list("att", "att"))
  expect_true(is.finite(v[1, 1]))

  expect_warning(vb <- vcov(e, method = "bootstrap"), "undefined")
  expect_true(is.na(vb[1, 1]))
})

test_that("confint has the right shape and brackets the estimate", {
  vg <- readRDS(test_path("fixtures", "variance_golden.rds"))
  m <- vg$multi
  e <- sdid(m$Y, m$N0, m$T0)
  ci <- confint(e, method = "jackknife")
  expect_equal(dim(ci), c(1L, 2L))
  expect_equal(rownames(ci), "att")
  expect_match(colnames(ci)[1], "2.5")
  expect_lt(ci[1, 1], as.numeric(e))
  expect_gt(ci[1, 2], as.numeric(e))
})

test_that("tidy / glance / augment follow broom conventions", {
  vg <- readRDS(test_path("fixtures", "variance_golden.rds"))
  m <- vg$multi
  e <- sdid(m$Y, m$N0, m$T0)

  td <- tidy(e)
  expect_s3_class(td, "tbl_df")
  expect_equal(td$term, "att")
  expect_false("std.error" %in% names(td))

  set.seed(1)
  td2 <- tidy(e, conf.int = TRUE, method = "jackknife")
  expect_true(all(c("std.error", "conf.low", "conf.high") %in% names(td2)))
  expect_lt(td2$conf.low, td2$estimate)

  g <- glance(e)
  expect_s3_class(g, "tbl_df")
  expect_equal(g$n.treated, nrow(m$Y) - m$N0)
  expect_lte(g$n0.effective, g$n.control)

  a <- augment(e)
  expect_equal(nrow(a), ncol(m$Y))
  expect_named(a, c("time", "treated", ".fitted", ".resid", "period"))
})

test_that("augment(conf.int) resampling methods add per-period .se", {
  vg <- readRDS(test_path("fixtures", "variance_golden.rds"))
  m <- vg$multi
  e <- sdid(m$Y, m$N0, m$T0)

  a <- augment(e, conf.int = TRUE, method = "jackknife")
  expect_true(all(c(".se", ".conf.low", ".conf.high") %in% names(a)))
  expect_equal(nrow(a), ncol(m$Y))
  expect_true(all(a$.se >= 0))
  expect_true(all(a$.conf.low <= a$.resid + 1e-8 & a$.resid - 1e-8 <= a$.conf.high))

  ac <- augment(e, conf.int = TRUE, method = "jackknife", target = "counterfactual")
  expect_equal((ac$.conf.low + ac$.conf.high) / 2, ac$.fitted)

  set.seed(7)
  b1 <- augment(e, conf.int = TRUE, method = "bootstrap", replications = 100)$.se
  set.seed(7)
  b2 <- augment(e, conf.int = TRUE, method = "bootstrap", replications = 100)$.se
  expect_identical(b1, b2)

  # resampling methods are guarded against covariates
  set.seed(1)
  ecov <- sdid(m$Y, m$N0, m$T0,
               X = array(stats::rnorm(prod(dim(m$Y))), c(dim(m$Y), 1)))
  expect_error(augment(ecov, conf.int = TRUE, method = "bootstrap"), "covariate")
})

test_that("augment(conf.int) defaults to conformal intervals", {
  vg <- readRDS(test_path("fixtures", "variance_golden.rds"))
  m <- vg$multi
  e <- sdid(m$Y, m$N0, m$T0)

  a <- suppressWarnings(augment(e, conf.int = TRUE)) # default method = conformal
  expect_true(all(c(".conf.low", ".conf.high", ".p.value") %in% names(a)))
  expect_false(".se" %in% names(a)) # conformal yields intervals, not an SE
  # symmetric (absolute) band brackets the point effect
  expect_true(all(a$.conf.low <= a$.resid + 1e-8 & a$.resid - 1e-8 <= a$.conf.high))
  expect_equal((a$.conf.low + a$.conf.high) / 2, a$.resid)
  expect_true(all(a$.p.value > 0 & a$.p.value <= 1))

  info <- attr(a, "conformal")
  expect_equal(info$method, "conformal")
  expect_true(info$support >= 1)

  # signed score allows asymmetry (band is not centred on .resid in general)
  as <- suppressWarnings(augment(e, conf.int = TRUE, score = "signed"))
  expect_true(all(as$.conf.low <= as$.conf.high))

  # conformal works with covariates (residuals are covariate-adjusted)
  set.seed(1)
  ecov <- sdid(m$Y, m$N0, m$T0,
               X = array(stats::rnorm(prod(dim(m$Y))), c(dim(m$Y), 1)))
  expect_s3_class(suppressWarnings(augment(ecov, conf.int = TRUE)), "tbl_df")

  # requesting an unachievable level warns (diagnostic A)
  w <- testthat::capture_warnings(augment(e, conf.int = TRUE, conf.level = 0.999))
  expect_true(any(grepl("achievable", w)))
})

test_that("normalized conformal varies width by period; absolute is flat", {
  vg <- readRDS(test_path("fixtures", "variance_golden.rds"))
  m <- vg$multi
  e <- sdid(m$Y, m$N0, m$T0)

  an <- suppressWarnings(augment(e, conf.int = TRUE)) # default = normalized
  expect_equal(attr(an, "conformal")$score, "normalized")
  hw_n <- (an$.conf.high - an$.conf.low) / 2
  expect_gt(stats::sd(hw_n), 0) # non-uniform width (fans where warranted)
  # still symmetric about the point effect
  expect_equal((an$.conf.low + an$.conf.high) / 2, an$.resid)

  ab <- suppressWarnings(augment(e, conf.int = TRUE, score = "absolute"))
  hw_a <- (ab$.conf.high - ab$.conf.low) / 2
  expect_equal(stats::sd(hw_a), 0) # constant width

  # normalized-signed: per-period width AND asymmetric tails
  asn <- suppressWarnings(augment(e, conf.int = TRUE, score = "normalized-signed"))
  hw_sn <- (asn$.conf.high - asn$.conf.low) / 2
  expect_gt(stats::sd(hw_sn), 0) # fans
  mid <- (asn$.conf.low + asn$.conf.high) / 2
  expect_false(isTRUE(all.equal(mid, asn$.resid))) # not symmetric about .resid
})

test_that("conformal_test gives a joint p-value and average-effect interval", {
  vg <- readRDS(test_path("fixtures", "variance_golden.rds"))
  m <- vg$multi
  e <- sdid(m$Y, m$N0, m$T0)

  ct <- suppressWarnings(conformal_test(e))
  expect_s3_class(ct, "conformal_test")
  expect_true(ct$p.value > 0 && ct$p.value <= 1)
  expect_equal(ct$block, ncol(m$Y) - m$T0) # default block = post length
  if (!is.na(ct$conf.low)) {
    expect_true(ct$conf.low <= ct$estimate && ct$estimate <= ct$conf.high)
  }
  expect_output(print(ct), "whole-path")

  # block longer than the pre-period is an error
  expect_error(conformal_test(e, block = m$T0 + 1), "block")
})

test_that("conformal_diagnostics reports in-time placebo coverage", {
  vg <- readRDS(test_path("fixtures", "variance_golden.rds"))
  m <- vg$multi
  e <- sdid(m$Y, m$N0, m$T0)

  d <- suppressWarnings(conformal_diagnostics(e, conf.level = 0.9))
  expect_s3_class(d, "tbl_df")
  expect_named(d, c("time", "residual", "covered"))
  expect_equal(nrow(d), m$T0)
  expect_true(is.logical(d$covered))
  expect_true(attr(d, "empirical") >= 0 && attr(d, "empirical") <= 1)
  expect_equal(attr(d, "nominal"), 0.9)
})

test_that("predict / fitted / residuals describe the counterfactual", {
  vg <- readRDS(test_path("fixtures", "variance_golden.rds"))
  m <- vg$multi
  e <- sdid(m$Y, m$N0, m$T0)
  p <- predict(e)
  expect_length(p, ncol(m$Y))
  expect_identical(unname(fitted(e)), unname(p))
  r <- residuals(e)
  # residuals = treated - counterfactual; near zero over the pre-period.
  expect_lt(mean(abs(r[seq_len(m$T0)])), mean(abs(r[(m$T0 + 1):ncol(m$Y)])))
})

test_that("predict(interval = 'confidence') returns an lm-style band", {
  vg <- readRDS(test_path("fixtures", "variance_golden.rds"))
  m <- vg$multi
  e <- sdid(m$Y, m$N0, m$T0)

  pm <- suppressWarnings(predict(e, interval = "confidence"))
  expect_true(is.matrix(pm))
  expect_equal(colnames(pm), c("fit", "lwr", "upr"))
  expect_equal(nrow(pm), ncol(m$Y))
  expect_equal(unname(pm[, "fit"]), unname(predict(e)))
  expect_true(all(pm[, "lwr"] <= pm[, "fit"] + 1e-8 & pm[, "fit"] - 1e-8 <= pm[, "upr"]))

  # predict() and augment() share the engine, so the bands agree.
  a <- suppressWarnings(augment(e, conf.int = TRUE, target = "counterfactual"))
  expect_equal(unname(pm[, "lwr"]), a$.conf.low)
  expect_equal(unname(pm[, "upr"]), a$.conf.high)

  # fitted() forwards the interval argument.
  expect_true(is.matrix(suppressWarnings(fitted(e, interval = "confidence"))))
})

test_that("se attached at fit is reported by tidy and print", {
  vg <- readRDS(test_path("fixtures", "variance_golden.rds"))
  m <- vg$multi
  set.seed(1)
  e <- sdid(m$Y, m$N0, m$T0, se = "jackknife")
  expect_true("std.error" %in% names(tidy(e)))
  expect_output(print(e), "Std. error")
})
