# Staggered adoption: detection, cohort aggregation, and guards.

make_staggered <- function() {
  set.seed(11)
  N <- 30L
  T <- 12L
  df <- expand.grid(unit = 1:N, time = 1:T)
  df <- df[order(df$unit, df$time), ]
  adopt <- ifelse(df$unit %in% 19:24, 7L, ifelse(df$unit %in% 25:30, 10L, Inf))
  df$treated <- as.integer(df$time >= adopt)
  df$y <- stats::rnorm(N * T) + 0.1 * df$unit + 0.05 * df$time + 1.5 * df$treated
  df
}

test_that("staggered adoption is detected and announced", {
  df <- make_staggered()
  expect_message(
    sdid(df, outcome = y, unit = unit, time = time, treatment = treated),
    "[Ss]taggered"
  )
})

test_that("aggregated ATT equals the cell-count-weighted mean of cohort block fits", {
  df <- make_staggered()
  fit <- suppressMessages(sdid(df, outcome = y, unit = unit, time = time, treatment = treated))
  expect_s3_class(fit, "sdid")
  expect_true(isTRUE(attr(fit, "staggered")))

  # Independent reconstruction via the matrix (block) interface.
  p <- suppressMessages(panel_matrices(df, unit = unit, time = time, outcome = y, treatment = treated))
  never <- which(is.na(p$adopt))
  taus <- numeric(length(p$cohorts))
  ws <- numeric(length(p$cohorts))
  for (i in seq_along(p$cohorts)) {
    a <- p$cohorts[i]
    rows <- c(never, which(p$adopt == a))
    taus[i] <- as.numeric(sdid(p$Y[rows, , drop = FALSE], length(never), a - 1L))
    ws[i] <- sum(p$adopt == a, na.rm = TRUE) * (ncol(p$Y) - (a - 1L))
  }
  expect_equal(as.numeric(fit), sum(ws * taus) / sum(ws), tolerance = 1e-10)
})

test_that("block adoption is unaffected (no staggered routing or alert)", {
  s <- panel_matrices(california_prop99)
  expect_false(isTRUE(s$staggered))
  expect_silent(
    e <- sdid(california_prop99, outcome = PacksPerCapita, unit = State,
              time = Year, treatment = treated)
  )
  expect_false(isTRUE(attr(e, "staggered")))
})

test_that("non-absorbing treatment is rejected", {
  df <- make_staggered()
  # toggle one unit off after adoption
  df$treated[df$unit == 19 & df$time == 9] <- 0L
  expect_error(
    suppressMessages(sdid(df, outcome = y, unit = unit, time = time, treatment = treated)),
    "absorbing"
  )
})

test_that("supported generics work on staggered fits; single-block ones guard", {
  df <- make_staggered()
  fit <- suppressMessages(sdid(df, outcome = y, unit = unit, time = time, treatment = treated))
  # work
  expect_equal(unname(coef(fit)), as.numeric(fit))
  expect_equal(tidy(fit)$estimate, as.numeric(fit))
  expect_true(glance(fit)$staggered)
  expect_output(print(fit), "staggered")
  # vcov works now (Phase 2); the remaining single-block views are Phase 3.
  expect_error(predict(fit), "staggered")
  expect_error(plot(fit), "staggered")
  expect_error(omega(fit), "staggered")
  expect_error(summary(fit), "staggered")
})

test_that("staggered variance: bootstrap is reproducible, jackknife deterministic, both positive", {
  df <- make_staggered()
  fit <- suppressMessages(sdid(df, outcome = y, unit = unit, time = time, treatment = treated))

  set.seed(1)
  v1 <- as.numeric(vcov(fit, method = "bootstrap", replications = 100))
  set.seed(1)
  v2 <- as.numeric(vcov(fit, method = "bootstrap", replications = 100))
  expect_identical(v1, v2)           # reproducible under set.seed
  expect_gt(v1, 0)

  jk1 <- as.numeric(vcov(fit, method = "jackknife"))
  jk2 <- as.numeric(vcov(fit, method = "jackknife"))
  expect_identical(jk1, jk2)         # deterministic
  expect_gt(jk1, 0)

  # confint and tidy now work for staggered fits.
  set.seed(2)
  ci <- confint(fit, method = "jackknife")
  expect_equal(dim(ci), c(1L, 2L))
  expect_lt(ci[1, 1], as.numeric(fit))
  set.seed(2)
  td <- tidy(fit, conf.int = TRUE, method = "jackknife")
  expect_true(all(c("std.error", "conf.low", "conf.high") %in% names(td)))

  # placebo works too (needs more never-treated than treated: 18 > 12 here).
  set.seed(5)
  p1 <- as.numeric(vcov(fit, method = "placebo", replications = 100))
  set.seed(5)
  p2 <- as.numeric(vcov(fit, method = "placebo", replications = 100))
  expect_identical(p1, p2)
  expect_gt(p1, 0)
})

test_that("staggered se = attaches inference reported by print", {
  df <- make_staggered()
  set.seed(3)
  fit <- suppressMessages(
    sdid(df, outcome = y, unit = unit, time = time, treatment = treated, se = "jackknife")
  )
  expect_true("std.error" %in% names(tidy(fit)))
  expect_output(print(fit), "Std. error")
})

test_that("staggered respects method = and matches per-cohort sc fits", {
  df <- make_staggered()
  fit <- suppressMessages(
    sdid(df, outcome = y, unit = unit, time = time, treatment = treated, method = "did")
  )
  p <- suppressMessages(panel_matrices(df, unit = unit, time = time, outcome = y, treatment = treated))
  never <- which(is.na(p$adopt))
  taus <- numeric(length(p$cohorts))
  ws <- numeric(length(p$cohorts))
  for (i in seq_along(p$cohorts)) {
    a <- p$cohorts[i]
    rows <- c(never, which(p$adopt == a))
    taus[i] <- as.numeric(sdid(p$Y[rows, , drop = FALSE], length(never), a - 1L, method = "did"))
    ws[i] <- sum(p$adopt == a, na.rm = TRUE) * (ncol(p$Y) - (a - 1L))
  }
  expect_equal(as.numeric(fit), sum(ws * taus) / sum(ws), tolerance = 1e-10)
})
