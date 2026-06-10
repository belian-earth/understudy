# Getting started with sdidrs ---------------------------------------------------
# Draft for vignette("sdidrs"). Estimate a synthetic difference-in-differences
# effect from a long panel, inspect it, and plot it.

library(sdidrs)

# --- Data ---------------------------------------------------------------------
# A long, balanced panel: one row per unit-time, with a 0/1 treatment flag that
# switches on (simultaneously, for the treated units) at the adoption period.
head(california_prop99)

# --- Estimate -----------------------------------------------------------------
# sdid() goes straight from the data frame to an estimate. Columns are referred
# to lazily: bare names, strings, or positions all work.
est <- sdid(california_prop99,
            outcome = PacksPerCapita, unit = State, time = Year, treatment = treated)
est

# The print method shows the estimate, the design, the effective (weight-
# concentration adjusted) sample sizes, and the most influential weights.

# --- The estimators -----------------------------------------------------------
# Synthetic diff-in-diff is the default. The synthetic-control and classical
# difference-in-differences special cases are one call away. (Canonical Prop 99
# numbers: sdid ~ -15.6, sc ~ -19.6, did ~ -27.3.)
setup <- panel_matrices(california_prop99)        # -> Y, N0, T0, W, X
round(c(
  sdid = as.numeric(sdid(setup$Y, setup$N0, setup$T0)),
  sc   = as.numeric(sdid(setup$Y, setup$N0, setup$T0, method = "sc")),
  did  = as.numeric(sdid(setup$Y, setup$N0, setup$T0, method = "did"))
), 2)

# --- Extract ------------------------------------------------------------------
coef(est)                       # c(att = -15.60)
head(omega(est))                # unit weights  (lambda(), betas() likewise)
summary(est)$dimensions         # design + effective sizes

# --- Plot ---------------------------------------------------------------------
plot(est)                       # treated vs synthetic-control counterfactual
plot(est, type = "weights")     # the influential control units
