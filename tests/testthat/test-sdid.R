# Dataframe-first sdid() interface.

test_that("sdid matches the matrix interface", {
  setup <- panel_matrices(california_prop99)
  e_mat <- synthdid_estimate(setup$Y, setup$N0, setup$T0)
  e_df <- sdid(california_prop99, outcome = PacksPerCapita, unit = State,
               time = Year, treatment = treated)
  expect_s3_class(e_df, "synthdid_estimate")
  expect_equal(as.numeric(e_df), as.numeric(e_mat))
})

test_that("sdid accepts bare names, strings, and positional defaults alike", {
  e_bare <- sdid(california_prop99, outcome = PacksPerCapita, unit = State,
                 time = Year, treatment = treated)
  e_str <- sdid(california_prop99, outcome = "PacksPerCapita", unit = "State",
                time = "Year", treatment = "treated")
  e_pos <- sdid(california_prop99, outcome = 3, unit = 1, time = 2, treatment = 4)
  expect_equal(as.numeric(e_bare), as.numeric(e_str))
  expect_equal(as.numeric(e_bare), as.numeric(e_pos))
})

# A small balanced panel with covariates and simultaneous adoption.
cov_panel <- local({
  set.seed(5)
  N <- 12L; T <- 8L
  df <- expand.grid(unit = 1:N, year = 1:T)
  df <- df[order(df$unit, df$year), ]
  df$x1 <- stats::rnorm(N * T)
  df$x2 <- stats::rnorm(N * T)
  df$y <- stats::rnorm(N * T) + 0.6 * df$x1 - 0.3 * df$x2
  df$treated <- as.integer(df$unit > 9L & df$year > 5L)
  df
})

test_that("sdid handles covariates via bare names and strings identically", {
  a <- sdid(cov_panel, outcome = y, unit = unit, time = year, treatment = treated,
            covariates = c(x1, x2))
  b <- sdid(cov_panel, outcome = "y", unit = "unit", time = "year",
            treatment = "treated", covariates = c("x1", "x2"))
  expect_equal(as.numeric(a), as.numeric(b))
  expect_length(attr(a, "weights")$beta, 2)

  setup <- panel_matrices(cov_panel, unit = unit, time = year, outcome = y,
                          treatment = treated, covariates = c(x1, x2))
  e <- synthdid_estimate(setup$Y, setup$N0, setup$T0, X = setup$X)
  expect_equal(as.numeric(a), as.numeric(e))
})

test_that("a single covariate works as a bare name or string", {
  a <- sdid(cov_panel, outcome = y, unit = unit, time = year, treatment = treated,
            covariates = x1)
  b <- sdid(cov_panel, outcome = y, unit = unit, time = year, treatment = treated,
            covariates = "x1")
  expect_equal(as.numeric(a), as.numeric(b))
  expect_length(attr(a, "weights")$beta, 1)
})

test_that("mixing bare names and strings in covariates is an error", {
  expect_error(
    sdid(cov_panel, outcome = y, unit = unit, time = year, treatment = treated,
         covariates = c(x1, "x2")),
    "not a mix"
  )
})

test_that("panel_matrices returns a 0-column covariate array by default", {
  setup <- panel_matrices(california_prop99)
  expect_equal(dim(setup$X)[3], 0)
  expect_equal(dim(setup$X)[1:2], dim(setup$Y))
})
