# Spatial synthetic difference-in-differences (Serenini & Masek 2024). Extends
# SDID with a spatial-spillover term so the direct effect and the spillover from
# treated neighbours are estimated jointly, rather than confounded when SUTVA is
# violated by geographic interference (e.g. conservation "leakage"). Algorithm 1:
# fit SDID weights on the pure controls only, then a weighted two-way fixed-
# effects regression of the outcome on the treatment and the neighbour-exposure
# (W D)_it, weighted by omega_i * lambda_t.

#' Spatial synthetic difference-in-differences
#'
#' Fits the spatial SDID estimator of Serenini & Masek (2024), which augments
#' [sdid()] with a spillover term to separate the **direct** effect on treated
#' units from the **spillover** onto their neighbours. Units are partitioned, via
#' a spatial weight matrix `W`, into directly treated, spillover-exposed (an
#' untreated unit with a treated neighbour), and pure controls. SDID unit and
#' time weights are fit on the pure controls; a weighted two-way fixed-effects
#' regression on the treatment indicator and the exposure `(W D)_it` then
#' recovers the direct effect and the spillover coefficient jointly.
#'
#' Construct `W` with [spatial_knn()], [spatial_inverse_distance()],
#' [spatial_contiguity()], or any matrix you like (row-standardise with
#' [row_standardize()]). Currently a single (block) adoption date is supported.
#'
#' @param data A long, balanced data frame.
#' @param outcome,unit,time,treatment Column references (bare name, string, or
#'   position), as in [sdid()].
#' @param W An `N x N` spatial weight matrix. If its `dimnames` are unit names it
#'   is aligned to the data; otherwise rows/columns are assumed to be in sorted
#'   unit order.
#' @param row_standardize Logical; row-standardise `W` so each row sums to one
#'   (exposure then lies in `[0, 1]`).
#' @return An object of class `spatial_sdid`: a list with `att` (the direct
#'   effect), `spillover` (the spillover coefficient per unit of exposure), `ate`
#'   (the implied population effect, `att * (1 + mean exposure)`), the fitted
#'   pure-control `weights`, and a `partition` of unit counts.
#' @references Serenini & Masek (2024), "Spatial Synthetic
#'   Difference-in-Differences," SSRN 4736857. Arkhangelsky et al. (2021).
#'   Reference implementation: Greathouse, `mlsynth` (Python),
#'   <https://github.com/jgreathouse9/mlsynth>.
#' @seealso [sdid()], [spatial_knn()], [row_standardize()]
#' @export
spatial_sdid <- function(data, outcome = 3, unit = 1, time = 2, treatment = 4,
                         W, row_standardize = TRUE) {
  if (!is.data.frame(data)) cli::cli_abort("{.arg data} must be a data frame.")
  outcome <- resolve_column(rlang::enquo(outcome), data, "outcome")
  unit <- resolve_column(rlang::enquo(unit), data, "unit")
  time <- resolve_column(rlang::enquo(time), data, "time")
  treatment <- resolve_column(rlang::enquo(treatment), data, "treatment")

  data <- data[order(data[[unit]], data[[time]]), ]
  uns <- unique(as.character(data[[unit]]))
  tms <- unique(data[[time]])
  N <- length(uns)
  Tn <- length(tms)
  if (nrow(data) != N * Tn) {
    cli::cli_abort("{.arg data} must be a balanced panel (one row per unit and time).")
  }
  Y <- matrix(data[[outcome]], N, Tn, byrow = TRUE, dimnames = list(uns, tms))
  D <- matrix(as.integer(data[[treatment]]), N, Tn, byrow = TRUE, dimnames = list(uns, tms))

  if (!is.matrix(W) || nrow(W) != N || ncol(W) != N) {
    cli::cli_abort("{.arg W} must be an {N} x {N} matrix (one row/column per unit).")
  }
  if (!is.null(rownames(W))) W <- W[uns, uns, drop = FALSE]
  if (row_standardize) W <- row_standardize(W)
  E <- W %*% D # neighbour-treatment exposure (W D)_it

  # Partition: directly treated, spillover-exposed (untreated, treated neighbour),
  # and pure controls (untreated, never exposed).
  direct <- which(rowSums(D) > 0)
  others <- setdiff(seq_len(N), direct)
  exposed <- others[rowSums(E[others, , drop = FALSE] > 1e-12) > 0]
  pure <- setdiff(others, exposed)
  if (length(direct) < 1) cli::cli_abort("No treated units.")
  if (length(pure) < 2) {
    cli::cli_abort("Need at least 2 pure-control units (untreated with no treated neighbours).")
  }

  # Block adoption only (single date).
  adopt <- apply(D[direct, , drop = FALSE], 1, function(r) which(r == 1)[1])
  if (length(unique(adopt)) != 1) {
    cli::cli_abort(c(
      "{.fn spatial_sdid} currently supports a single (block) adoption date.",
      "i" = "The treated units adopt at different times."
    ))
  }
  T0 <- adopt[1] - 1L
  T_post <- Tn - T0

  # SDID unit/time weights on the pure controls (treated = directly-treated mean).
  Ysub <- rbind(Y[pure, , drop = FALSE], Y[direct, , drop = FALSE])
  storage.mode(Ysub) <- "double"
  sd_fit <- sdid_fit(Ysub, N0 = length(pure), T0 = T0)
  w <- attr(sd_fit, "weights")

  # Full weight vectors for the WLS.
  omega <- numeric(N)
  omega[pure] <- w$omega
  omega[direct] <- 1 / length(direct)
  if (length(exposed)) omega[exposed] <- 1 / length(exposed)
  lam <- numeric(Tn)
  lam[seq_len(T0)] <- w$lambda
  lam[(T0 + 1L):Tn] <- 1 / T_post

  # Weighted two-way FE regression: y ~ mu + alpha_i + beta_t + tau D + tau_s E.
  has_spill <- any(abs(E) > 1e-12)
  grid <- expand.grid(i = seq_len(N), t = seq_len(Tn))
  reg <- data.frame(
    y = Y[cbind(grid$i, grid$t)],
    d = D[cbind(grid$i, grid$t)],
    e = E[cbind(grid$i, grid$t)],
    unit = factor(grid$i),
    time = factor(grid$t),
    wt = omega[grid$i] * lam[grid$t]
  )
  form <- if (has_spill) y ~ d + e + unit + time else y ~ d + unit + time
  wls <- stats::lm(form, data = reg, weights = reg$wt)
  cf <- stats::coef(wls)
  tau <- unname(cf["d"])
  tau_s <- if (has_spill && !is.na(cf["e"])) unname(cf["e"]) else 0

  treated_union <- c(direct, exposed)
  bar_wd <- if (length(treated_union)) {
    mean(E[treated_union, (T0 + 1L):Tn, drop = FALSE])
  } else {
    0
  }
  ate <- if (bar_wd != 0) tau * (1 + bar_wd) else tau

  structure(
    list(
      att = tau, spillover = tau_s, ate = ate,
      exposure = bar_wd,
      weights = list(omega = w$omega, lambda = w$lambda),
      partition = c(direct = length(direct), spillover = length(exposed),
                    pure_control = length(pure)),
      T0 = T0, units = uns
    ),
    class = "spatial_sdid"
  )
}

#' @rdname spatial_sdid
#' @param x A `spatial_sdid`.
#' @param digits Significant digits for printing.
#' @param ... Ignored.
#' @method print spatial_sdid
#' @export
print.spatial_sdid <- function(x, digits = 4, ...) {
  p <- x$partition
  lines <- cli::cli_fmt({
    cli::cli_rule(left = "{.strong Spatial synthetic diff-in-diff}")
    cli::cli_dl(c(
      "Direct effect" = "{.strong {format(x$att, digits = digits)}}",
      "Spillover" = "{format(x$spillover, digits = digits)} per unit exposure",
      "Population ATE" = "{format(x$ate, digits = digits)}",
      "Units" = "{p['direct']} treated, {p['spillover']} spillover-exposed, \\
                 {p['pure_control']} pure control{?s}"
    ))
  })
  cat(lines, sep = "\n")
  cat("\n")
  invisible(x)
}

# --- spatial weight matrix helpers ------------------------------------------

#' Spatial weight matrix constructors
#'
#' Helpers for the `W` argument of [spatial_sdid()].
#' `row_standardize()` scales each row to sum to one (so exposure is a weighted
#' average of neighbours' treatment); `spatial_knn()` connects each unit to its
#' `k` nearest neighbours by coordinates; `spatial_inverse_distance()` uses
#' distance-decay weights `1 / d^power`; `spatial_contiguity()` builds a binary
#' adjacency matrix from a neighbour list or 0/1 matrix.
#'
#' @param W A square numeric matrix.
#' @param coords A numeric matrix or data frame of coordinates (one row per
#'   unit); row names, if present, label the units.
#' @param k Number of nearest neighbours.
#' @param power Distance-decay exponent.
#' @param adjacency A named list mapping each unit to a vector of neighbour names,
#'   or a square 0/1 adjacency matrix.
#' @param row_standardized Logical; row-standardise the result.
#' @return A spatial weight matrix.
#' @name spatial_weights
#' @examples
#' co <- matrix(runif(20), 10, 2, dimnames = list(letters[1:10], NULL))
#' spatial_knn(co, k = 3)
NULL

#' @rdname spatial_weights
#' @export
row_standardize <- function(W) {
  rs <- rowSums(W)
  rs[rs == 0] <- 1
  W / rs
}

#' @rdname spatial_weights
#' @export
spatial_knn <- function(coords, k, row_standardized = TRUE) {
  d <- as.matrix(stats::dist(coords))
  n <- nrow(d)
  if (k < 1 || k >= n) cli::cli_abort("{.arg k} must be between 1 and {n - 1}.")
  W <- t(vapply(seq_len(n), function(i) {
    z <- numeric(n)
    z[order(d[i, ])[2:(k + 1)]] <- 1 # nearest k excluding self
    z
  }, numeric(n)))
  dimnames(W) <- list(rownames(coords), rownames(coords))
  if (row_standardized) row_standardize(W) else W
}

#' @rdname spatial_weights
#' @export
spatial_inverse_distance <- function(coords, power = 1, row_standardized = TRUE) {
  d <- as.matrix(stats::dist(coords))
  W <- 1 / (d^power)
  W[!is.finite(W)] <- 0
  diag(W) <- 0
  dimnames(W) <- list(rownames(coords), rownames(coords))
  if (row_standardized) row_standardize(W) else W
}

#' @rdname spatial_weights
#' @export
spatial_contiguity <- function(adjacency, row_standardized = TRUE) {
  if (is.matrix(adjacency)) {
    W <- (adjacency != 0) * 1
  } else {
    units <- names(adjacency)
    if (is.null(units)) cli::cli_abort("{.arg adjacency} list must be named by unit.")
    W <- t(vapply(units, function(u) {
      z <- stats::setNames(numeric(length(units)), units)
      z[adjacency[[u]]] <- 1
      z
    }, numeric(length(units))))
    dimnames(W) <- list(units, units)
  }
  diag(W) <- 0
  if (row_standardized) row_standardize(W) else W
}
