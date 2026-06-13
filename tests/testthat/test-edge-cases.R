# Regression tests for the input-validation and staggered-S3 fixes: degenerate
# inputs must fail with a clear cli error naming the problem (not a Rust panic,
# a silent NaN, or an opaque "Must not be NA."), and the staggered S3 surface
# must behave consistently.

test_that("matrix method rejects N0 = 0 / T0 = 0 with a clear error (no Rust panic)", {
  set.seed(1)
  Y <- matrix(stats::rnorm(40), 8, 5)
  expect_error(sdid(Y, N0 = 0, T0 = 3, se = FALSE), "at least 1")
  expect_error(sdid(Y, N0 = 3, T0 = 0, se = FALSE), "at least 1")
})

test_that("a single pre-period uses a defined noise scale instead of erroring", {
  set.seed(1)
  Y <- matrix(stats::rnorm(40), 8, 5)
  est <- sdid(Y, N0 = 3, T0 = 1, se = FALSE)
  expect_true(is.finite(as.numeric(est)))
})

test_that("a zero-variance outcome errors clearly rather than returning NaN", {
  df <- california_prop99
  df$PacksPerCapita <- 10
  expect_error(
    sdid(df, outcome = PacksPerCapita, unit = State, time = Year, treatment = treated),
    "zero variation"
  )
})

test_that("collinear projected covariates error and name the offending column", {
  df <- california_prop99
  df$x1 <- as.numeric(df$Year)
  df$x2 <- df$x1
  expect_error(
    sdid(df, outcome = PacksPerCapita, unit = State, time = Year,
         treatment = treated, covariates = c(x1, x2)),
    "collinear"
  )
  # The optimized method is unaffected (no projection OLS).
  expect_no_error(
    sdid(df, outcome = PacksPerCapita, unit = State, time = Year,
         treatment = treated, covariates = c(x1, x2), cov_method = "optimized")
  )
})

test_that("format() works on a staggered fit", {
  stg <- suppressMessages(sdid(gender_quota, outcome = womparl, unit = country,
                               time = year, treatment = quota))
  f <- format(stg)
  expect_length(f, 1L)
  expect_match(f, "staggered")
  expect_match(f, "cohorts=7")
})

test_that("staggered accessors name the called generic and point to $fit", {
  stg <- suppressMessages(sdid(gender_quota, outcome = womparl, unit = country,
                               time = year, treatment = quota))
  # The error must name the actual generic, not predict(), and the remedy must
  # point at attr(x, "blocks")[[i]]$fit (the metadata list is one level up).
  expect_error(sigma(stg), "sigma")
  expect_error(omega(stg), "blocks.*\\$fit")
  err <- tryCatch(sigma(stg), error = function(e) conditionMessage(e))
  expect_false(grepl("predict", err))
  # The remedy actually works.
  expect_no_error(omega(attr(stg, "blocks")[[1]]$fit))
})

test_that("a factor or logical treatment yields a numeric W matrix", {
  df <- california_prop99
  df$treated <- factor(df$treated)
  p <- panel_matrices(df, unit = State, time = Year, outcome = PacksPerCapita,
                      treatment = treated)
  expect_true(is.numeric(p$W))
  expect_setequal(unique(as.vector(p$W)), c(0, 1))
})

test_that("duplicated unit-time rows get a distinct message from a missing cell", {
  df <- california_prop99
  dup <- rbind(df, df[1, ])
  expect_error(
    panel_matrices(dup, unit = State, time = Year, outcome = PacksPerCapita,
                   treatment = treated),
    "duplicated"
  )
})
