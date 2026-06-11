# Event-study (dynamic) effects: block and staggered.

test_that("event_study traces the dynamic path for a block fit", {
  vg <- readRDS(test_path("fixtures", "variance_golden.rds"))
  m <- vg$multi
  e <- sdid(m$Y, m$N0, m$T0)

  es <- event_study(e)
  expect_s3_class(es, "event_study")
  expect_named(es, c("event_time", "estimate", "n_cohorts", "n_treated"))
  expect_true(0 %in% es$event_time)
  expect_true(all(es$n_cohorts == 1L)) # one cohort
  # pre-treatment gaps are smaller than post-treatment effects
  expect_lt(
    mean(abs(es$estimate[es$event_time < 0])),
    mean(abs(es$estimate[es$event_time >= 0]))
  )
})

test_that("event_study aggregates staggered cohorts by event time", {
  set.seed(11)
  N <- 30L
  T <- 12L
  df <- expand.grid(unit = 1:N, time = 1:T)
  df <- df[order(df$unit, df$time), ]
  adopt <- ifelse(df$unit %in% 19:24, 7L, ifelse(df$unit %in% 25:30, 10L, Inf))
  df$treated <- as.integer(df$time >= adopt)
  df$y <- stats::rnorm(N * T) + 0.1 * df$unit + 0.05 * df$time + 1.5 * df$treated
  fit <- suppressMessages(
    sdid(df, outcome = y, unit = unit, time = time, treatment = treated)
  )

  es <- event_study(fit)
  expect_s3_class(es, "event_study")
  expect_true(0 %in% es$event_time)
  expect_true(any(es$n_cohorts == 2L)) # both cohorts overlap somewhere

  # balanced keeps only event times common to all cohorts
  esb <- event_study(fit, balanced = TRUE)
  expect_true(all(esb$n_cohorts == 2L))
  expect_true(nrow(esb) <= nrow(es))
})

test_that("event_study conformal bands use the pre-event reference", {
  vg <- readRDS(test_path("fixtures", "variance_golden.rds"))
  m <- vg$multi
  e <- sdid(m$Y, m$N0, m$T0)

  es <- suppressWarnings(event_study(e, conf.int = TRUE))
  expect_true(all(c(".conf.low", ".conf.high", ".p.value") %in% names(es)))
  expect_true(all(es$.conf.low <= es$estimate + 1e-8 &
    es$estimate - 1e-8 <= es$.conf.high))
  expect_true(all(es$.p.value > 0 & es$.p.value <= 1))
  expect_equal(attr(es, "conformal")$method, "conformal")

  # signed bands need not be symmetric about the estimate
  ess <- suppressWarnings(event_study(e, conf.int = TRUE, score = "signed"))
  expect_true(all(ess$.conf.low <= ess$.conf.high))
})
