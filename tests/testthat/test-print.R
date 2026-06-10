# Print / format / summary surface.

test_that("print renders the design and weights", {
  s <- panel_matrices(california_prop99)
  e <- synthdid_estimate(s$Y, s$N0, s$T0)
  expect_output(print(e), "Synthetic diff-in-diff")
  expect_output(print(e), "Estimate")
  expect_output(print(e), "Controls")
  expect_invisible(print(e))
})

test_that("sc and did estimators are labelled", {
  s <- panel_matrices(california_prop99)
  expect_output(print(sc_estimate(s$Y, s$N0, s$T0)), "Synthetic control")
  expect_output(print(did_estimate(s$Y, s$N0, s$T0)), "Difference-in-differences")
})

test_that("format is a concise one-liner", {
  s <- panel_matrices(california_prop99)
  e <- synthdid_estimate(s$Y, s$N0, s$T0)
  f <- format(e)
  expect_type(f, "character")
  expect_length(f, 1)
  expect_match(f, "N0=38")
})

test_that("summary returns estimate, se and dimensions", {
  vg <- readRDS(test_path("fixtures", "variance_golden.rds"))
  m <- vg$multi
  e <- synthdid_estimate(m$Y, m$N0, m$T0)
  s <- summary(e, fast = TRUE)
  expect_named(s, c("estimate", "se", "controls", "periods", "dimensions"))
  expect_equal(s$estimate, as.numeric(e))
  expect_true(is.finite(s$se))
  expect_true(s$dimensions[["N0.effective"]] <= s$dimensions[["N0"]])
})

test_that("synthdid_controls returns sorted, labelled weights", {
  s <- panel_matrices(california_prop99)
  e <- synthdid_estimate(s$Y, s$N0, s$T0)
  ctab <- synthdid_controls(e, weight.type = "omega")
  expect_gte(nrow(ctab), 1)
  expect_true(all(diff(ctab[, 1]) <= 0))
  expect_false(is.null(rownames(ctab)))
})
