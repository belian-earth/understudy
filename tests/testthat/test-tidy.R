# Accessors, base generics (coef/vcov/confint), and broom methods.

test_that("accessors return the estimate and weights", {
  s <- panel_matrices(california_prop99)
  e <- synthdid_estimate(s$Y, s$N0, s$T0)
  expect_named(coef(e), "att")
  expect_equal(unname(coef(e)), as.numeric(e))
  expect_length(omega(e), s$N0)
  expect_length(lambda(e), s$T0)
  expect_length(betas(e), 0)
  expect_equal(weights(e)$omega, omega(e))
})

test_that("vcov auto-selects, names 'att', and warns to NA when undefined", {
  s <- panel_matrices(california_prop99)
  e <- synthdid_estimate(s$Y, s$N0, s$T0)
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
  e <- synthdid_estimate(m$Y, m$N0, m$T0)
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
  e <- synthdid_estimate(m$Y, m$N0, m$T0)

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

test_that("predict / fitted / residuals describe the counterfactual", {
  vg <- readRDS(test_path("fixtures", "variance_golden.rds"))
  m <- vg$multi
  e <- synthdid_estimate(m$Y, m$N0, m$T0)
  p <- predict(e)
  expect_length(p, ncol(m$Y))
  expect_identical(unname(fitted(e)), unname(p))
  r <- residuals(e)
  # residuals = treated - counterfactual; near zero over the pre-period.
  expect_lt(mean(abs(r[seq_len(m$T0)])), mean(abs(r[(m$T0 + 1):ncol(m$Y)])))
})

test_that("se attached at fit is reported by tidy and print", {
  vg <- readRDS(test_path("fixtures", "variance_golden.rds"))
  m <- vg$multi
  set.seed(1)
  e <- synthdid_estimate(m$Y, m$N0, m$T0, se = "jackknife")
  expect_true("std.error" %in% names(tidy(e)))
  expect_output(print(e), "Std. error")
})
