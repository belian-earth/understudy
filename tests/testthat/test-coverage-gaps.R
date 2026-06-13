# Pinned-number regression guards for features previously covered only by shape
# / loose-tolerance smoke tests (spatial, conformal score variants, power /
# balance, staggered + optimized covariates). These pin the current numeric
# output so a regression that preserves the shape but moves the numbers fails.

test_that("spatial_sdid pins the direct, spillover, and aggregate effects", {
  set.seed(7)
  N <- 20L; Tn <- 12L; T0 <- 8L
  coords <- matrix(stats::runif(N * 2), N, 2)
  W <- spatial_knn(coords, k = 4)
  D <- matrix(0L, N, Tn); D[1:4, (T0 + 1L):Tn] <- 1L
  E <- W %*% D
  Y <- outer(stats::rnorm(N), rep(1, Tn)) + outer(rep(1, N), 0.1 * (1:Tn)) +
    3 * D + 1.5 * E + matrix(stats::rnorm(N * Tn, sd = 0.2), N, Tn)
  df <- expand.grid(time = 1:Tn, unit = 1:N)
  df <- df[order(df$unit, df$time), ]
  df$y <- Y[cbind(df$unit, df$time)]
  df$d <- D[cbind(df$unit, df$time)]
  fit <- spatial_sdid(df, outcome = y, unit = unit, time = time,
                      treatment = d, W = W)
  expect_equal(fit$att, 3.1064655275, tolerance = 1e-6)
  expect_equal(fit$spillover, 2.0509101977, tolerance = 1e-6)
  expect_equal(fit$ate, 3.9744485425, tolerance = 1e-6)
  expect_equal(unname(fit$partition), c(4, 13, 3))
})

test_that("conformal score variants pin half-width and p-value totals", {
  vg <- readRDS(test_path("fixtures", "variance_golden.rds"))
  m <- vg$multi
  e <- sdid(m$Y, m$N0, m$T0)
  expect_pin <- function(score, mean_hw, sd_hw, sum_p) {
    a <- suppressWarnings(augment(e, conf.int = TRUE, score = score))
    hw <- (a$.conf.high - a$.conf.low) / 2
    expect_equal(mean(hw), mean_hw, tolerance = 1e-6)
    expect_equal(stats::sd(hw), sd_hw, tolerance = 1e-6)
    expect_equal(sum(a$.p.value), sum_p, tolerance = 1e-6)
  }
  expect_pin("normalized", 0.52684304, 0.24001435, 63.63636364)
  expect_pin("absolute", 0.42915226, 0.00000000, 61.80165289)
  expect_pin("signed", 0.33925818, 0.00000000, 64.04958678)
  expect_pin("normalized-signed", 0.42195473, 0.19223029, 67.42148760)
})

test_that("power_analysis and balance pin their California diagnostics", {
  s <- panel_matrices(california_prop99)
  e <- sdid(s$Y, s$N0, s$T0)
  pa <- power_analysis(e)
  expect_equal(attr(pa, "sigma"), 1.77735968, tolerance = 1e-6)
  expect_equal(attr(pa, "rho"), 0.18338671, tolerance = 1e-6)
  expect_equal(pa$mde[nrow(pa)], 1.70280432, tolerance = 1e-6)
  expect_equal(pa$mde.percent[nrow(pa)], 2.24189401, tolerance = 1e-5)
  b <- balance(e)
  expect_equal(attr(b, "smd.abs.max"), 0.0169320697, tolerance = 1e-6)
})

test_that("staggered + optimized covariates: SE is computed on the adjusted outcome", {
  # The staggered SE residualises each cohort by its stored beta before the
  # fixed-weight contraction, so it is computed on the same covariate-adjusted
  # outcome as the point estimate (not the raw outcome).
  set.seed(11)
  N <- 30L; T <- 12L
  df <- expand.grid(unit = 1:N, time = 1:T)
  df <- df[order(df$unit, df$time), ]
  adopt <- ifelse(df$unit %in% 19:24, 7L, ifelse(df$unit %in% 25:30, 10L, Inf))
  df$treated <- as.integer(df$time >= adopt)
  df$x1 <- stats::rnorm(N * T)
  df$y <- stats::rnorm(N * T) + 0.1 * df$unit + 0.05 * df$time +
    1.5 * df$treated + 0.7 * df$x1
  fit <- suppressMessages(sdid(df, outcome = y, unit = unit, time = time,
                               treatment = treated, covariates = x1,
                               cov_method = "optimized"))
  expect_equal(as.numeric(fit), 1.56205245, tolerance = 1e-5)
  # Jackknife is deterministic (leave-one-out), so pin the value directly.
  jk <- as.numeric(vcov(fit, method = "jackknife"))
  expect_equal(jk, 0.07607010, tolerance = 1e-5)
  expect_gt(jk, 0)
})
