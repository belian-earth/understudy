# Inference with sdid ---------------------------------------------------------
# Draft for vignette("inference"). Standard errors, confidence intervals, the
# tidy workflow, and parallelism.
sdid_threads(18)
library(understudy)

# A panel with several treated units so every SE method is defined.
set.seed(42)
N <- 60
T <- 40
N0 <- 50
T0 <- 30
mu <- outer(stats::rnorm(N, sd = 2), rep(1, T)) + outer(rep(1, N), 0.1 * (1:T))
Y <- mu + matrix(stats::rnorm(N * T, sd = 0.5), N, T)
Y[(N0 + 1):N, (T0 + 1):T] <- Y[(N0 + 1):N, (T0 + 1):T] + 1.5 # treatment effect
est <- sdid(Y, N0, T0)

# --- vcov / confint behave like any R model object ----------------------------
# method = NULL (default) auto-selects: placebo for a single treated unit,
# bootstrap otherwise. The parameter is the average treatment effect, "att".
set.seed(1)
vcov(est) # 1x1 variance matrix, named "att"
confint(est) # 1x2 interval, "2.5 %" / "97.5 %"

# Pick a method explicitly. An undefined method warns and returns NA rather than
# erroring (e.g. bootstrap/jackknife with a single treated unit).
set.seed(1)
confint(est, method = "jackknife")

# --- The tidy workflow --------------------------------------------------------
# tidy() is the one-stop summary; conf.int = TRUE adds the interval.
set.seed(1)
tidy(est, conf.int = TRUE)
glance(est) # design facts: counts, effective sizes

# --- Attach inference at fit time ---------------------------------------------
# se = TRUE (auto method) or a method name stashes the SE on the object, which
# print() and tidy() then report. Set the seed first for reproducibility.
set.seed(1)
est_se <- sdid(Y, N0, T0, se = "bootstrap")
est_se # print now shows the standard error
confint(est_se, method = "bootstrap") # confint works as before
tidy(est_se)
augment(est_se) # adds se to the augment() output as well

augment(est_se) |>
  tidyr::pivot_longer(
    c(treated, .fitted),
    names_to = "type",
    values_to = "value"
  ) |>
  ggplot(aes(time, value, color = type)) +
  geom_line() +
  theme_minimal()


# --- Parallelism and reproducibility ------------------------------------------
# Bootstrap/placebo refits run in parallel (rayon). Resampling indices are drawn
# in R, so results are identical regardless of thread count and reproducible
# under set.seed().
sdid_threads()
sdid_threads(parallel::detectCores())
set.seed(7)
a <- sqrt(vcov(est, method = "bootstrap", replications = 400))
sdid_threads(1)
set.seed(7)
b <- sqrt(vcov(est, method = "bootstrap", replications = 400))
identical(a, b) # TRUE
