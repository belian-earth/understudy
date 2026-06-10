# scratch.R --------------------------------------------------------------------
# A playground for sdidrs: synthetic difference-in-differences with a Rust
# backend. Run top to bottom, or step through section by section.
#
#   library(devtools); load_all()      # to use the in-development source
# or
#   library(sdidrs)                    # to use the installed package

library(sdidrs)

# ==============================================================================
# 1. Data and reshaping
# ==============================================================================
# The package ships the California Proposition 99 tobacco panel (long form):
# State x Year x PacksPerCapita, with a 0/1 treatment indicator.
head(california_prop99)
str(california_prop99)

# panel_matrices() reshapes a long, balanced panel into the wide layout the
# estimators need: an N x T outcome matrix Y (controls first, treated last),
# the number of control units N0, and the number of pre-treatment periods T0.
setup <- panel_matrices(california_prop99)
str(setup, max.level = 1)
setup$Y[1:4, 1:6]          # units x years
c(N0 = setup$N0, T0 = setup$T0, N1 = nrow(setup$Y) - setup$N0)

# Columns can be referred to *lazily* — bare names, strings, or positions all
# work (an ergonomic improvement over the reference package, which only takes
# raw vectors). These three are equivalent:
s1 <- panel_matrices(california_prop99, unit = State, time = Year,
                     outcome = PacksPerCapita, treatment = treated)
s2 <- panel_matrices(california_prop99, unit = "State", time = "Year")
s3 <- panel_matrices(california_prop99, 1, 2, 3, 4)
identical(s1$Y, s2$Y) && identical(s1$Y, s3$Y)

# Or skip the reshaping entirely: sdid() goes straight from a long data frame to
# an estimate (same lazy column refs, same returned object).
sdid(california_prop99, outcome = PacksPerCapita, unit = State,
     time = Year, treatment = treated)

# ==============================================================================
# 2. The three estimators
# ==============================================================================
# All share the synthdid_estimate(Y, N0, T0) interface. Printing is rich:
# the estimate, the design, the *effective* (weight-concentration adjusted)
# sample sizes, and the most influential unit/time weights.
tau   <- synthdid_estimate(setup$Y, setup$N0, setup$T0)  # synthetic diff-in-diff
tau_sc  <- sc_estimate(setup$Y, setup$N0, setup$T0)      # synthetic control
tau_did <- did_estimate(setup$Y, setup$N0, setup$T0)     # difference-in-differences

tau
tau_sc
tau_did

# The canonical Prop 99 numbers (Arkhangelsky et al. 2021):
#   synthdid  ~ -15.60,  sc ~ -19.62,  did ~ -27.35
round(c(synthdid = as.numeric(tau),
        sc       = as.numeric(tau_sc),
        did      = as.numeric(tau_did)), 3)

# ==============================================================================
# 3. Inspecting an estimate
# ==============================================================================
# format() is a compact one-liner (handy inside other output):
format(tau)

# The fitted object carries everything as attributes:
w <- attr(tau, "weights")
str(w, max.level = 1)
attr(tau, "opts")[c("zeta.omega", "zeta.lambda", "max.iter")]

# Influential weights, sorted and truncated to the bulk of the mass:
synthdid_controls(tau, weight.type = "omega")   # units
synthdid_controls(tau, weight.type = "lambda")  # time periods

# summary() bundles the estimate, a standard error, the weight tables, and the
# design dimensions (N0.effective = 1 / sum(omega^2), likewise for T0):
summary(tau, fast = TRUE)$dimensions

# ------------------------------------------------------------------------------
# 3b. Idiomatic R surface: base generics, accessors, broom
# ------------------------------------------------------------------------------
coef(tau)                 # named numeric: c(att = -15.60)
omega(tau) |> head()      # unit weights      (lambda(), betas() likewise)
set.seed(1)
vcov(tau)                 # 1x1 variance, method auto-selected (placebo here)
confint(tau)              # 1x2 interval, "2.5 %" / "97.5 %"

# broom: tidy / glance / augment return tibbles that compose with the tidyverse
tidy(tau, conf.int = TRUE)
glance(tau)
augment(tau)              # per-period: treated, .fitted (counterfactual), .resid

# predict() / fitted() / residuals(): the synthetic-control counterfactual and
# the gap (≈ 0 pre-treatment, the dynamic effect after).
head(predict(tau))
tail(residuals(tau))      # post-period residuals trace the treatment effect

# ------------------------------------------------------------------------------
# 3c. Plotting (tinyplot: base graphics, light dependency)
# ------------------------------------------------------------------------------
plot(tau)                 # treated vs synthetic-control counterfactual over time
plot(tau, type = "weights")  # the influential control units (omega)

# ==============================================================================
# 4. Standard errors / inference
# ==============================================================================
# Three methods (Arkhangelsky et al.): bootstrap, jackknife, placebo.
# California has a single treated unit, so only the placebo SE is defined
# (bootstrap and jackknife correctly return NA, matching the reference).
set.seed(1)
synthdid_se(tau, method = "placebo", replications = 200)   # ~10.4
synthdid_se(tau, method = "bootstrap")                     # NA (1 treated unit)
synthdid_se(tau, method = "jackknife")                     # NA (1 treated unit)

# vcov() returns the variance (SE^2); synthdid_se() its square root.
vcov(tau, method = "placebo", replications = 100)

# ==============================================================================
# 5. A multi-treated panel: all SE methods + parallelism
# ==============================================================================
# Build a synthetic balanced panel with several treated units so bootstrap and
# jackknife are defined.
set.seed(42)
N <- 60; T <- 40; N0 <- 50; T0 <- 30
mu <- outer(stats::rnorm(N, sd = 2), rep(1, T)) + outer(rep(1, N), 0.1 * (1:T))
Ym <- mu + matrix(stats::rnorm(N * T, sd = 0.5), N, T)
Ym[(N0 + 1):N, (T0 + 1):T] <- Ym[(N0 + 1):N, (T0 + 1):T] + 1.5   # treatment effect
rownames(Ym) <- sprintf("unit%02d", 1:N); colnames(Ym) <- 1:T

em <- synthdid_estimate(Ym, N0, T0)
em

set.seed(7)
c(bootstrap = synthdid_se(em, method = "bootstrap", replications = 200),
  jackknife = synthdid_se(em, method = "jackknife"),
  placebo   = synthdid_se(em, method = "placebo",   replications = 200))

# The bootstrap/placebo refits run in parallel in Rust (rayon). The resampling
# indices are drawn in R, so results are *identical* regardless of thread count
# and reproducible under set.seed().
sdid_get_threads()
sdid_set_threads(parallel::detectCores())
set.seed(7); fast <- system.time(synthdid_se(em, method = "bootstrap", replications = 500))
sdid_set_threads(1)
set.seed(7); slow <- system.time(synthdid_se(em, method = "bootstrap", replications = 500))
cat(sprintf("bootstrap x500: %d threads %.2fs vs 1 thread %.2fs\n",
            parallel::detectCores(), fast[["elapsed"]], slow[["elapsed"]]))

# ==============================================================================
# 6. Covariates
# ==============================================================================
# Time-varying covariates enter as an N x T x C array; their coefficients beta
# are fit jointly with the weights and the outcome is adjusted before
# contraction. The print method reports beta.
set.seed(99)
C <- 2
X <- array(stats::rnorm(N * T * C), dim = c(N, T, C))
Yc <- Ym + 0.8 * X[, , 1] - 0.4 * X[, , 2]

ec <- synthdid_estimate(Yc, N0, T0, X = X)
ec
attr(ec, "weights")$beta          # estimated covariate coefficients

# Variance works with covariates too (each refit re-fits beta):
set.seed(7)
synthdid_se(ec, method = "placebo", replications = 100)

# A single covariate may be passed as a plain matrix:
synthdid_estimate(Yc, N0, T0, X = X[, , 1])

# From a long data frame, sdid() takes covariates by bare name or by string
# (all of one kind, not mixed):
long <- data.frame(
  unit = rep(1:N, each = T), time = rep(1:T, times = N),
  y = as.vector(t(Yc)), price = as.vector(t(X[, , 1])), income = as.vector(t(X[, , 2])),
  treated = as.vector(t((row(Yc) > N0) & (col(Yc) > T0))) + 0
)
sdid(long, outcome = y, unit = unit, time = time, treatment = treated,
     covariates = c(price, income))                 # bare names
sdid(long, outcome = "y", unit = "unit", time = "time", treatment = "treated",
     covariates = c("price", "income"))             # strings

# ==============================================================================
# 7. Reproducibility
# ==============================================================================
# Same seed -> identical SE, on any number of threads.
set.seed(123); a <- synthdid_se(em, method = "placebo", replications = 200)
set.seed(123); b <- synthdid_se(em, method = "placebo", replications = 200)
identical(a, b)
