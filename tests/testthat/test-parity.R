# Parity against the reference synthdid implementation. Fixtures are generated
# from synthdid::: internals (see data-raw / fixture generator) and stored under
# fixtures/. The headline target is the canonical California Prop 99 estimate.

golden <- readRDS(test_path("fixtures", "california_golden.rds"))

test_that("Rust Frank-Wolfe solver matches synthdid::sc.weight.fw (lambda problem)", {
  s <- golden$solver$lambda
  out <- sdidrs:::sc_weight_fw(s$input, zeta = s$zeta, intercept = s$intercept,
                      lambda = NULL, min.decrease = s$min.decrease, max.iter = s$max.iter)
  expect_equal(length(out$lambda), length(s$lambda))
  expect_equal(out$lambda, s$lambda, tolerance = 1e-6)
  expect_equal(out$vals, s$vals, tolerance = 1e-6)
})

test_that("Rust Frank-Wolfe solver matches synthdid::sc.weight.fw (omega problem)", {
  s <- golden$solver$omega
  out <- sdidrs:::sc_weight_fw(s$input, zeta = s$zeta, intercept = s$intercept,
                      lambda = NULL, min.decrease = s$min.decrease, max.iter = s$max.iter)
  expect_equal(out$lambda, s$lambda, tolerance = 1e-6)
  expect_equal(out$vals, s$vals, tolerance = 1e-6)
})

test_that("synthdid_estimate reproduces the canonical California Prop 99 estimate", {
  e <- synthdid_estimate(golden$Y, golden$N0, golden$T0)
  expect_equal(as.numeric(e), golden$estimate, tolerance = 1e-5)
  expect_equal(as.numeric(e), -15.60383, tolerance = 1e-4)
})

test_that("fitted weights match the reference", {
  e <- synthdid_estimate(golden$Y, golden$N0, golden$T0)
  w <- attr(e, "weights")
  expect_equal(w$lambda, golden$weights$lambda, tolerance = 1e-5)
  expect_equal(w$omega, golden$weights$omega, tolerance = 1e-5)
  # Sparsity pattern should match exactly.
  expect_equal(which(w$lambda > 1e-10), which(golden$weights$lambda > 1e-10))
  expect_equal(which(w$omega > 1e-10), which(golden$weights$omega > 1e-10))
})

test_that("panel_matrices reproduces the synthdid layout and accepts lazy columns", {
  setup <- panel_matrices(california_prop99)
  expect_equal(dim(setup$Y), dim(golden$Y))
  expect_equal(setup$N0, golden$N0)
  expect_equal(setup$T0, golden$T0)
  expect_equal(unname(setup$Y), unname(golden$Y), tolerance = 1e-12)

  lazy <- panel_matrices(california_prop99, unit = State, time = Year,
                         outcome = PacksPerCapita, treatment = treated)
  expect_equal(setup$Y, lazy$Y)
})
