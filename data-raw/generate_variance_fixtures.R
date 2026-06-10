# Upstream SE fixtures under fixed seeds for variance parity tests.
suppressMessages(library(synthdid))

# California: single treated unit -> only placebo is defined.
data(california_prop99)
sc <- panel.matrices(california_prop99)
eca <- synthdid_estimate(sc$Y, sc$N0, sc$T0)
set.seed(42); ca_placebo <- as.numeric(sqrt(vcov(eca, method = "placebo", replications = 200)))

# Multi-treated low-rank panel: all three methods defined.
set.seed(2024); d <- synthdid:::random.low.rank()
em <- synthdid_estimate(d$Y, d$N0, d$T0)
set.seed(7);  m_boot <- as.numeric(sqrt(vcov(em, method = "bootstrap", replications = 200)))
m_jack <- as.numeric(sqrt(vcov(em, method = "jackknife")))
set.seed(7);  m_plac <- as.numeric(sqrt(vcov(em, method = "placebo",   replications = 200)))

fix <- list(
  california = list(Y = sc$Y, N0 = sc$N0, T0 = sc$T0,
                    seed = 42L, replications = 200L, placebo_se = ca_placebo),
  multi = list(Y = d$Y, N0 = d$N0, T0 = d$T0,
               seed = 7L, replications = 200L,
               bootstrap_se = m_boot, jackknife_se = m_jack, placebo_se = m_plac)
)
saveRDS(fix, "tests/testthat/fixtures/variance_golden.rds")
cat(sprintf("california placebo se = %.8f\n", ca_placebo))
cat(sprintf("multi bootstrap=%.8f jackknife=%.8f placebo=%.8f\n", m_boot, m_jack, m_plac))
cat("saved variance fixture\n")
