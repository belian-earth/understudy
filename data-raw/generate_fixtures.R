suppressMessages(library(synthdid))
data(california_prop99)
s <- panel.matrices(california_prop99)
Y <- s$Y; N0 <- s$N0; T0 <- s$T0
N <- nrow(Y); T <- ncol(Y)

# default params exactly as synthdid_estimate computes them
noise.level <- sd(apply(Y[1:N0,1:T0], 1, diff))
eta.omega   <- ((N-N0)*(T-T0))^(1/4)
eta.lambda  <- 1e-6
zeta.omega  <- eta.omega  * noise.level
zeta.lambda <- eta.lambda * noise.level
min.decrease <- 1e-5 * noise.level
max.iter <- 1e4

Yc <- synthdid:::collapsed.form(Y, N0, T0)

# ---- solver-level fixtures: single deterministic sc.weight.fw calls (no sparsify) ----
# lambda problem: input Yc[1:N0, ], zeta.lambda, intercept TRUE
lam_in  <- Yc[1:N0, , drop=FALSE]
lam_out <- synthdid:::sc.weight.fw(lam_in, zeta=zeta.lambda, intercept=TRUE,
                                   lambda=NULL, min.decrease=min.decrease, max.iter=max.iter)
# omega problem: input t(Yc[, 1:T0]), zeta.omega, intercept TRUE
om_in  <- t(Yc[, 1:T0, drop=FALSE])
om_out <- synthdid:::sc.weight.fw(om_in, zeta=zeta.omega, intercept=TRUE,
                                  lambda=NULL, min.decrease=min.decrease, max.iter=max.iter)

# ---- end-to-end fixture ----
e <- synthdid_estimate(Y, N0, T0)
w <- attr(e, 'weights')

fix <- list(
  Y=Y, N0=N0, T0=T0,
  params=list(noise.level=noise.level, eta.omega=eta.omega, eta.lambda=eta.lambda,
              zeta.omega=zeta.omega, zeta.lambda=zeta.lambda,
              min.decrease=min.decrease, max.iter=max.iter),
  Yc=Yc,
  solver=list(
    lambda=list(input=lam_in, zeta=zeta.lambda, intercept=TRUE, min.decrease=min.decrease,
                max.iter=max.iter, lambda=lam_out$lambda,
                vals=lam_out$vals[!is.na(lam_out$vals)], niter=sum(!is.na(lam_out$vals))),
    omega =list(input=om_in,  zeta=zeta.omega,  intercept=TRUE, min.decrease=min.decrease,
                max.iter=max.iter, lambda=om_out$lambda,
                vals=om_out$vals[!is.na(om_out$vals)], niter=sum(!is.na(om_out$vals)))
  ),
  estimate=as.numeric(e),
  weights=list(lambda=w$lambda, omega=w$omega)
)
saveRDS(fix, "/home/hugh/belian/sdidrs/tests/testthat/fixtures/california_golden.rds")

cat("estimate        :", fix$estimate, "\n")
cat("lambda solver it :", fix$solver$lambda$niter, " final lambda:", paste(round(lam_out$lambda,4), collapse=" "), "\n")
cat("omega  solver it :", fix$solver$omega$niter, " nnz omega:", sum(om_out$lambda>1e-10), "\n")
cat("dim lam_in:", paste(dim(lam_in),collapse="x"), " dim om_in:", paste(dim(om_in),collapse="x"), "\n")
cat("saved fixture OK\n")
