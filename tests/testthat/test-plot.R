# Plotting runs without error and returns the estimate invisibly.
# (Graphics content isn't asserted; we draw to a throwaway device.)

test_that("plot draws both views and returns invisibly", {
  s <- panel_matrices(california_prop99)
  e <- synthdid_estimate(s$Y, s$N0, s$T0)
  tmp <- tempfile(fileext = ".pdf")
  grDevices::pdf(tmp)
  on.exit({
    grDevices::dev.off()
    unlink(tmp)
  })
  expect_invisible(plot(e))
  expect_invisible(plot(e, type = "weights"))
  expect_error(plot(e, type = "nope"))
})

test_that("plot works with covariates and the sc/did variants", {
  cg <- readRDS(test_path("fixtures", "covariate_golden.rds"))
  ec <- synthdid_estimate(cg$Y, cg$N0, cg$T0, X = cg$X, max.iter = cg$var_max_iter)
  s <- panel_matrices(california_prop99)
  tmp <- tempfile(fileext = ".pdf")
  grDevices::pdf(tmp)
  on.exit({
    grDevices::dev.off()
    unlink(tmp)
  })
  expect_invisible(plot(ec))
  expect_invisible(plot(sc_estimate(s$Y, s$N0, s$T0)))
  expect_invisible(plot(did_estimate(s$Y, s$N0, s$T0)))
})
