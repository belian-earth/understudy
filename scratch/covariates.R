# Covariates and the matrix interface ------------------------------------------
# Draft for vignette("covariates"). Time-varying covariates, plus the low-level
# matrix interface for users who already hold their data as arrays.

library(understudy)

# --- Covariates from a long panel ---------------------------------------------
# Build a small balanced panel with two covariates and simultaneous adoption.
set.seed(5)
Np <- 12L; Tp <- 8L
panel <- expand.grid(unit = 1:Np, year = 1:Tp)
panel <- panel[order(panel$unit, panel$year), ]
panel$price <- stats::rnorm(Np * Tp)
panel$income <- stats::rnorm(Np * Tp)
panel$packs <- stats::rnorm(Np * Tp) + 0.6 * panel$price - 0.3 * panel$income
panel$treated <- as.integer(panel$unit > 9L & panel$year > 5L)

# covariates accept bare names OR strings (all of one kind, not a mix). Their
# coefficients are fit jointly with the weights and reported by print().
fit <- sdid(panel, outcome = packs, unit = unit, time = year, treatment = treated,
            covariates = c(price, income))
fit
betas(fit)                      # fitted covariate coefficients

# Variance works with covariates too (each refit re-fits the coefficients).
set.seed(1); tidy(fit, conf.int = TRUE, method = "placebo", replications = 100)

# --- The matrix interface -----------------------------------------------------
# If you already have an N x T outcome matrix (controls first, treated last;
# pre-periods first) and an N x T x C covariate array, call sdid()
# directly. panel_matrices() produces exactly this layout from a long panel.
mats <- panel_matrices(panel, unit = unit, time = year, outcome = packs,
                       treatment = treated, covariates = c(price, income))
str(mats, max.level = 1)        # Y, N0, T0, W, X
e_mat <- sdid(mats$Y, mats$N0, mats$T0, X = mats$X)
all.equal(as.numeric(e_mat), as.numeric(fit))   # same result, two front doors

# A single covariate may be passed as a plain matrix.
sdid(mats$Y, mats$N0, mats$T0, X = mats$X[, , 1])
