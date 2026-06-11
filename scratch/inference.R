# Inference with sdid ---------------------------------------------------------
# Draft for vignette("inference"). Standard errors, confidence intervals, the
# tidy workflow, and parallelism.
library(understudy)
library(ggplot2)
sdid_threads(18)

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

# --- Per-period uncertainty on the counterfactual -----------------------------
# augment(conf.int = TRUE) defaults to CONFORMAL intervals (Chernozhukov,
# Wuthrich & Zhu 2021): valid for a single treated unit, covariate-friendly, and
# calibrated to the pre-period fit. The default "normalized" score studentizes by
# a per-period scale so the band widens where the data warrant it. It adds
# .conf.low / .conf.high and a per-period .p.value for the null of no effect.
augment(est, conf.int = TRUE) # normalized effect band on .resid, with .p.value
augment(est, conf.int = TRUE, score = "signed") # asymmetric, constant width
augment(est, conf.int = TRUE, target = "counterfactual") # band on .fitted

# Check calibration before trusting the bands (in-time placebo coverage).
conformal_diagnostics(est)

# Per-period bands are pointwise (multiplicity across periods). For one joint
# statement, conformal_test() gives a serial-correlation-robust whole-path
# p-value (moving-block) plus a conformal interval for the average post effect.
conformal_test(est)

# The resampling methods (bootstrap/jackknife/placebo) give per-period .se
# instead; use them for many-treated / event-study designs.
set.seed(1)
augment(est, conf.int = TRUE, method = "placebo")

# Trajectory plot with the conformal band on the counterfactual.
augment(est, conf.int = TRUE, target = "counterfactual") |>
  ggplot(aes(time)) +
  geom_ribbon(aes(ymin = .conf.low, ymax = .conf.high), alpha = 0.2) +
  geom_line(aes(y = .fitted), linetype = "dashed") +
  geom_line(aes(y = treated)) +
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
