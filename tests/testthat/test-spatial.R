# Spatial SDID (Serenini & Masek 2024) and the weight-matrix helpers.

test_that("spatial_sdid recovers direct + spillover effects", {
  set.seed(7)
  N <- 20L
  Tn <- 12L
  T0 <- 8L
  coords <- matrix(stats::runif(N * 2), N, 2)
  W <- spatial_knn(coords, k = 4)
  D <- matrix(0L, N, Tn)
  D[1:4, (T0 + 1L):Tn] <- 1L
  E <- W %*% D
  tau <- 3
  taus <- 1.5
  Y <- outer(stats::rnorm(N), rep(1, Tn)) + outer(rep(1, N), 0.1 * (1:Tn)) +
    tau * D + taus * E + matrix(stats::rnorm(N * Tn, sd = 0.2), N, Tn)

  df <- expand.grid(time = 1:Tn, unit = 1:N)
  df <- df[order(df$unit, df$time), ]
  df$y <- Y[cbind(df$unit, df$time)]
  df$d <- D[cbind(df$unit, df$time)]

  fit <- spatial_sdid(df, outcome = y, unit = unit, time = time, treatment = d, W = W)
  expect_s3_class(fit, "spatial_sdid")
  expect_equal(fit$att, tau, tolerance = 0.5) # recovers the direct effect
  expect_equal(fit$spillover, taus, tolerance = 0.5) # recovers the spillover
  expect_true(sum(fit$partition) == N)
  expect_output(print(fit), "Spatial")
})

test_that("spatial_sdid with W = 0 reduces to plain sdid", {
  set.seed(8)
  N <- 16L
  Tn <- 10L
  T0 <- 6L
  D <- matrix(0L, N, Tn)
  D[1:3, (T0 + 1L):Tn] <- 1L
  Y <- outer(stats::rnorm(N), rep(1, Tn)) + outer(rep(1, N), 0.2 * (1:Tn)) +
    2 * D + matrix(stats::rnorm(N * Tn, sd = 0.3), N, Tn)
  df <- expand.grid(time = 1:Tn, unit = 1:N)
  df <- df[order(df$unit, df$time), ]
  df$y <- Y[cbind(df$unit, df$time)]
  df$d <- D[cbind(df$unit, df$time)]

  f0 <- spatial_sdid(df, outcome = y, unit = unit, time = time, treatment = d,
                     W = matrix(0, N, N), row_standardize = FALSE)
  e0 <- sdid(df, outcome = y, unit = unit, time = time, treatment = d)
  expect_equal(f0$spillover, 0)
  expect_equal(f0$att, as.numeric(e0), tolerance = 1e-4)
})

test_that("spatial weight helpers row-standardize", {
  co <- matrix(stats::runif(20), 10, 2)
  expect_equal(unname(rowSums(spatial_knn(co, k = 3))), rep(1, 10))
  expect_equal(unname(rowSums(spatial_inverse_distance(co))), rep(1, 10))
  adj <- list(a = c("b", "c"), b = "a", c = "a")
  expect_equal(unname(rowSums(spatial_contiguity(adj))), rep(1, 3))
})
