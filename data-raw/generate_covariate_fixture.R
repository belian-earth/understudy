suppressMessages(library(synthdid))
set.seed(99)
N <- 30; T <- 20; N0 <- 25; T0 <- 15; C <- 2
base <- matrix(rnorm(N * T), N, T) + outer(1:N, 1:T, function(i, j) 0.1 * i + 0.05 * j)
X <- array(rnorm(N * T * C), dim = c(N, T, C))
Y <- base + 0.5 * X[, , 1] - 0.3 * X[, , 2]
Y[(N0 + 1):N, (T0 + 1):T] <- Y[(N0 + 1):N, (T0 + 1):T] + 2  # treatment effect
# Point estimate at the default budget (for bit-identical point parity).
e <- synthdid_estimate(Y, N0, T0, X = X)
w <- attr(e, "weights")
# Variance from a capped-iteration fit so the (interpreted-R) refits are quick;
# parity holds for any shared max.iter since sdidrs uses the same opts.
seed <- 13L; reps <- 50L; var_max_iter <- 200L
ev <- synthdid_estimate(Y, N0, T0, X = X, max.iter = var_max_iter)
set.seed(seed); boot_se <- as.numeric(sqrt(vcov(ev, method = "bootstrap", replications = reps)))
jack_se <- as.numeric(sqrt(vcov(ev, method = "jackknife")))
set.seed(seed); plac_se <- as.numeric(sqrt(vcov(ev, method = "placebo", replications = reps)))
fix <- list(Y = Y, X = X, N0 = N0, T0 = T0,
            estimate = as.numeric(e), lambda = w$lambda, omega = w$omega, beta = w$beta,
            seed = seed, replications = reps, var_max_iter = var_max_iter,
            bootstrap_se = boot_se, jackknife_se = jack_se, placebo_se = plac_se)
saveRDS(fix, "tests/testthat/fixtures/covariate_golden.rds")
cat(sprintf("estimate=%.6f  beta=[%s]\n", fix$estimate, paste(sprintf("%.5f", fix$beta), collapse=", ")))
cat(sprintf("variance w/ covariates: boot=%.6f jack=%.6f placebo=%.6f\n", boot_se, jack_se, plac_se))
