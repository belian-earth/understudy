//! Covariate-adjusted SDID estimate.
//!
//! Port of `sc.weight.fw.covariates` (R/solver.R) and the covariate branch of
//! `synthdid_estimate`. The solver interleaves a single exact-line-search
//! Frank-Wolfe step for lambda and omega with a 1/t gradient step for the
//! covariate coefficients beta, on the collapsed panel. The stopping rule uses
//! `abs(.)` per upstream commit 70c1ce3. This path is not performance-critical
//! (covariates are uncommon and the collapsed problem is small), so the matrix
//! operations are written plainly for fidelity rather than speed.

use extendr_api::prelude::*;
use rayon::prelude::*;

use crate::estimate::{collapsed_form, opt_vec, sum_normalize};
use crate::threading::{get_num_threads, maybe_par};

/// `A %*% x` for a column-major `n x m` block.
fn matvec(a: &[f64], n: usize, m: usize, x: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0f64; n];
    for c in 0..m {
        let xc = x[c];
        let off = c * n;
        for r in 0..n {
            out[r] += a[off + r] * xc;
        }
    }
    out
}

/// Demean each column of a column-major `n x m` block.
fn demean_cols(a: &[f64], n: usize, m: usize) -> Vec<f64> {
    let mut out = a.to_vec();
    for c in 0..m {
        let off = c * n;
        let mean = out[off..off + n].iter().sum::<f64>() / n as f64;
        for r in 0..n {
            out[off + r] -= mean;
        }
    }
    out
}

/// Index of the first minimum (R's `which.min`).
fn which_min(v: &[f64]) -> usize {
    let mut idx = 0usize;
    let mut best = v[0];
    for (k, &val) in v.iter().enumerate().skip(1) {
        if val < best {
            best = val;
            idx = k;
        }
    }
    idx
}

/// `out = sum_k beta[k] * X[:, :, k]` for a column-major `n x t x ncov` array.
/// Port of `contract3`.
fn contract3(x: &[f64], n: usize, t: usize, ncov: usize, beta: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0f64; n * t];
    let plane = n * t;
    for k in 0..ncov {
        let bk = beta[k];
        if bk == 0.0 {
            continue;
        }
        let off = k * plane;
        for i in 0..plane {
            out[i] += bk * x[off + i];
        }
    }
    out
}

/// One Frank-Wolfe step (exact line search) for `||A x - b||^2 + eta ||x||^2`
/// over the simplex; `a` is column-major `n x m`. Updates `x` in place.
fn fw_step(a: &[f64], n: usize, m: usize, x: &mut [f64], b: &[f64], eta: f64) {
    let ax = matvec(a, n, m, x);
    let resid: Vec<f64> = (0..n).map(|i| ax[i] - b[i]).collect();
    // half.grad = t(A) %*% resid + eta * x
    let mut half_grad = vec![0.0f64; m];
    for c in 0..m {
        let off = c * n;
        let mut s = 0.0;
        for r in 0..n {
            s += a[off + r] * resid[r];
        }
        half_grad[c] = s + eta * x[c];
    }
    let i = which_min(&half_grad);

    let mut num = 0.0f64;
    let mut dx_sq = 0.0f64;
    for j in 0..m {
        let dxj = if j == i { 1.0 - x[j] } else { -x[j] };
        num -= half_grad[j] * dxj;
        dx_sq += dxj * dxj;
    }
    if dx_sq == 0.0 {
        return;
    }
    let off = i * n;
    let mut derr_sq = 0.0f64;
    for r in 0..n {
        let d = a[off + r] - ax[r];
        derr_sq += d * d;
    }
    let den = derr_sq + eta * dx_sq;
    let step = (num / den).clamp(0.0, 1.0);
    for j in 0..m {
        let dxj = if j == i { 1.0 - x[j] } else { -x[j] };
        x[j] += step * dxj;
    }
}

/// Result of one `update_weights` pass.
struct WeightState {
    lambda: Vec<f64>,
    omega: Vec<f64>,
    err_lambda: Vec<f64>, // length N0
    err_omega: Vec<f64>,  // length T0
    val: f64,
}

/// Build the transpose of the leading `t0` columns of a `rows x cols` block:
/// `t(yb[, 1:T0])`, a `t0 x rows` column-major matrix.
fn transpose_lead(yb: &[f64], rows: usize, t0: usize) -> Vec<f64> {
    let mut out = vec![0.0f64; t0 * rows];
    for i in 0..t0 {
        for j in 0..rows {
            out[j * t0 + i] = yb[i * rows + j];
        }
    }
    out
}

/// One `update.weights` pass: a Frank-Wolfe step for lambda and omega on the
/// beta-adjusted collapsed panel `yb` (`rows x cols`, rows = N0+1, cols = T0+1).
#[allow(clippy::too_many_arguments)]
fn update_weights(
    yb: &[f64],
    rows: usize,
    cols: usize,
    n0: usize,
    t0: usize,
    zeta_lambda: f64,
    zeta_omega: f64,
    lambda_intercept: bool,
    omega_intercept: bool,
    update_lambda: bool,
    update_omega: bool,
    mut lambda: Vec<f64>,
    mut omega: Vec<f64>,
) -> WeightState {
    // lambda problem: rows 0..N0 of yb, all cols.
    let mut y_lambda = vec![0.0f64; n0 * cols];
    for c in 0..cols {
        for r in 0..n0 {
            y_lambda[c * n0 + r] = yb[c * rows + r];
        }
    }
    if lambda_intercept {
        y_lambda = demean_cols(&y_lambda, n0, cols);
    }
    if update_lambda {
        let b: Vec<f64> = (0..n0).map(|r| y_lambda[t0 * n0 + r]).collect();
        fw_step(&y_lambda[0..t0 * n0], n0, t0, &mut lambda, &b, n0 as f64 * zeta_lambda * zeta_lambda);
    }
    // err.lambda = Y.lambda %*% c(lambda, -1)
    let ax = matvec(&y_lambda[0..t0 * n0], n0, t0, &lambda);
    let err_lambda: Vec<f64> = (0..n0).map(|r| ax[r] - y_lambda[t0 * n0 + r]).collect();

    // omega problem: t(yb[, 1:T0]) is t0 x rows.
    let mut y_omega = transpose_lead(yb, rows, t0);
    if omega_intercept {
        y_omega = demean_cols(&y_omega, t0, rows);
    }
    if update_omega {
        let b: Vec<f64> = (0..t0).map(|r| y_omega[n0 * t0 + r]).collect();
        fw_step(&y_omega[0..n0 * t0], t0, n0, &mut omega, &b, t0 as f64 * zeta_omega * zeta_omega);
    }
    // err.omega = Y.omega %*% c(omega, -1)
    let ao = matvec(&y_omega[0..n0 * t0], t0, n0, &omega);
    let err_omega: Vec<f64> = (0..t0).map(|r| ao[r] - y_omega[n0 * t0 + r]).collect();

    let pen = zeta_omega * zeta_omega * omega.iter().map(|v| v * v).sum::<f64>()
        + zeta_lambda * zeta_lambda * lambda.iter().map(|v| v * v).sum::<f64>();
    let val = pen
        + err_omega.iter().map(|v| v * v).sum::<f64>() / t0 as f64
        + err_lambda.iter().map(|v| v * v).sum::<f64>() / n0 as f64;

    WeightState { lambda, omega, err_lambda, err_omega, val }
}

/// Covariate solver. `yc` is the collapsed panel (`rows x cols`), `xc` the
/// collapsed covariates (`rows x cols x ncov`), all column-major. Returns
/// `(lambda, omega, beta)`.
#[allow(clippy::too_many_arguments)]
fn sc_weight_fw_covariates_core(
    yc: &[f64],
    rows: usize,
    cols: usize,
    xc: &[f64],
    ncov: usize,
    zeta_lambda: f64,
    zeta_omega: f64,
    lambda_intercept: bool,
    omega_intercept: bool,
    min_decrease: f64,
    max_iter: usize,
    lambda_init: Vec<f64>,
    omega_init: Vec<f64>,
    update_lambda: bool,
    update_omega: bool,
) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let n0 = rows - 1;
    let t0 = cols - 1;
    let plane = rows * cols;
    let mut beta = vec![0.0f64; ncov];
    let md2 = min_decrease * min_decrease;

    let update = |yb: &[f64], lam: Vec<f64>, om: Vec<f64>| {
        update_weights(
            yb, rows, cols, n0, t0, zeta_lambda, zeta_omega, lambda_intercept,
            omega_intercept, update_lambda, update_omega, lam, om,
        )
    };

    // Initial pass (advances weights once), before the beta loop.
    let yb = sub_contract(yc, xc, plane, ncov, &beta);
    let mut st = update(&yb, lambda_init, omega_init);

    let mut vals: Vec<f64> = Vec::new();
    loop {
        let iter = vals.len();
        if iter >= max_iter {
            break;
        }
        if !(iter < 2 || (vals[iter - 2] - vals[iter - 1]).abs() > md2) {
            break;
        }

        // grad.beta[k] = -( err.lambda . (Xk[1:N0,] c(lambda,-1)) / N0
        //                 + err.omega  . (t(Xk[,1:T0]) c(omega,-1)) / T0 )
        let mut grad = vec![0.0f64; ncov];
        for k in 0..ncov {
            let xk = &xc[k * plane..(k + 1) * plane];
            let mut term1 = 0.0f64;
            for i in 0..n0 {
                let mut v = 0.0f64;
                for j in 0..t0 {
                    v += xk[j * rows + i] * st.lambda[j];
                }
                v -= xk[t0 * rows + i];
                term1 += st.err_lambda[i] * v;
            }
            let mut term2 = 0.0f64;
            for i in 0..t0 {
                let mut v = 0.0f64;
                for j in 0..n0 {
                    v += xk[i * rows + j] * st.omega[j];
                }
                v -= xk[i * rows + n0];
                term2 += st.err_omega[i] * v;
            }
            grad[k] = -(term1 / n0 as f64 + term2 / t0 as f64);
        }

        let alpha = 1.0 / ((iter + 1) as f64);
        for k in 0..ncov {
            beta[k] -= alpha * grad[k];
        }
        let yb = sub_contract(yc, xc, plane, ncov, &beta);
        st = update(&yb, st.lambda, st.omega);
        vals.push(st.val);
    }

    (st.lambda, st.omega, beta)
}

/// `yc - contract3(xc, beta)` over `plane = rows*cols` elements.
fn sub_contract(yc: &[f64], xc: &[f64], plane: usize, ncov: usize, beta: &[f64]) -> Vec<f64> {
    let mut out = yc.to_vec();
    for k in 0..ncov {
        let bk = beta[k];
        if bk == 0.0 {
            continue;
        }
        let off = k * plane;
        for i in 0..plane {
            out[i] -= bk * xc[off + i];
        }
    }
    out
}

/// Covariate-adjusted SDID point estimate (pure Rust). Returns
/// `(estimate, omega, lambda, beta)`. `y`/`x` are full (uncollapsed) column-major
/// data; collapsing happens here. Warm starts default to uniform weights.
#[allow(clippy::too_many_arguments)]
pub(crate) fn sdid_point_cov(
    yd: &[f64],
    n: usize,
    t: usize,
    xd: &[f64],
    ncov: usize,
    n0: usize,
    t0: usize,
    zeta_lambda: f64,
    zeta_omega: f64,
    lambda_intercept: bool,
    omega_intercept: bool,
    update_lambda: bool,
    update_omega: bool,
    min_decrease: f64,
    max_iter: usize,
    lambda_warm: Option<Vec<f64>>,
    omega_warm: Option<Vec<f64>>,
) -> (f64, Vec<f64>, Vec<f64>, Vec<f64>) {
    let n1 = n - n0;
    let t1 = t - t0;
    let plane = n * t;

    let yc = collapsed_form(yd, n, t, n0, t0);
    let rows = n0 + 1;
    let cols = t0 + 1;
    let cplane = rows * cols;
    let mut xc = vec![0.0f64; cplane * ncov];
    for k in 0..ncov {
        let slice = &xd[k * plane..(k + 1) * plane];
        let ck = collapsed_form(slice, n, t, n0, t0);
        xc[k * cplane..(k + 1) * cplane].copy_from_slice(&ck);
    }

    let lambda_init = lambda_warm.unwrap_or_else(|| vec![1.0 / t0 as f64; t0]);
    let omega_init = omega_warm.unwrap_or_else(|| vec![1.0 / n0 as f64; n0]);

    let (lambda, omega, beta) = sc_weight_fw_covariates_core(
        &yc, rows, cols, &xc, ncov, zeta_lambda, zeta_omega, lambda_intercept,
        omega_intercept, min_decrease, max_iter, lambda_init, omega_init,
        update_lambda, update_omega,
    );

    // estimate = [-omega; 1/N1]' (Y - contract3(X, beta)) [-lambda; 1/T1]
    let xbeta = contract3(xd, n, t, ncov, &beta);
    let colvec: Vec<f64> = (0..t)
        .map(|c| if c < t0 { -lambda[c] } else { 1.0 / t1 as f64 })
        .collect();
    let mut yv = vec![0.0f64; n];
    for c in 0..t {
        let cc = colvec[c];
        let off = c * n;
        for r in 0..n {
            yv[r] += (yd[off + r] - xbeta[off + r]) * cc;
        }
    }
    let estimate: f64 = (0..n)
        .map(|r| {
            let rw = if r < n0 { -omega[r] } else { 1.0 / n1 as f64 };
            rw * yv[r]
        })
        .sum();

    (estimate, omega, lambda, beta)
}

/// Covariate-adjusted SDID point estimate (extendr entry point).
/// @noRd
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn sdid_estimate_cov_rs(
    y: RMatrix<f64>,
    x: RMatrix3D<f64>,
    n0: i32,
    t0: i32,
    zeta_lambda: f64,
    zeta_omega: f64,
    lambda_intercept: bool,
    omega_intercept: bool,
    update_lambda: bool,
    update_omega: bool,
    min_decrease: f64,
    max_iter: i32,
    lambda_warm: Doubles,
    omega_warm: Doubles,
) -> List {
    let (estimate, omega, lambda, beta) = sdid_point_cov(
        y.data(), y.nrows(), y.ncols(), x.data(), x.dim()[2], n0 as usize, t0 as usize,
        zeta_lambda, zeta_omega, lambda_intercept, omega_intercept, update_lambda,
        update_omega, min_decrease, max_iter.max(0) as usize,
        opt_vec(&lambda_warm), opt_vec(&omega_warm),
    );
    list!(estimate = estimate, omega = omega, lambda = lambda, beta = beta)
}

/// Variance refit driver for the covariate path. Mirrors `vcov_estimates_rs`
/// but gathers covariate rows too and refits via the covariate solver. With the
/// update flags false (jackknife) lambda/omega are held fixed while beta is
/// still re-solved, matching the reference.
/// @noRd
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn vcov_estimates_cov_rs(
    y: RMatrix<f64>,
    x: RMatrix3D<f64>,
    t0: i32,
    lambda_full: Doubles,
    omega_full: Doubles,
    index_batch: List,
    n0_batch: Integers,
    zeta_lambda: f64,
    zeta_omega: f64,
    lambda_intercept: bool,
    omega_intercept: bool,
    update_lambda: bool,
    update_omega: bool,
    min_decrease: f64,
    max_iter: i32,
) -> Doubles {
    let n = y.nrows();
    let t = y.ncols();
    let ncov = x.dim()[2];
    let t0 = t0 as usize;
    let max_iter = max_iter.max(0) as usize;
    let y_data: Vec<f64> = y.data().to_vec();
    let x_data: Vec<f64> = x.data().to_vec();
    let lambda_full = opt_vec(&lambda_full).unwrap_or_default();
    let omega_full = opt_vec(&omega_full).unwrap_or_default();
    let plane = n * t;

    let reps: Vec<(Vec<usize>, usize)> = index_batch
        .iter()
        .zip(n0_batch.iter())
        .map(|((_, idx), n0)| {
            let v: Vec<usize> = Integers::try_from(idx)
                .expect("index batch must contain integer vectors")
                .iter()
                .map(|i| i.inner() as usize)
                .collect();
            (v, n0.inner() as usize)
        })
        .collect();

    let refit = |(index, n0): &(Vec<usize>, usize)| -> f64 {
        let n_sub = index.len();
        let n0 = *n0;
        let plane_sub = n_sub * t;
        let mut y_sub = vec![0.0f64; plane_sub];
        for c in 0..t {
            for (r, &src) in index.iter().enumerate() {
                y_sub[c * n_sub + r] = y_data[c * n + src];
            }
        }
        let mut x_sub = vec![0.0f64; plane_sub * ncov];
        for k in 0..ncov {
            for c in 0..t {
                for (r, &src) in index.iter().enumerate() {
                    x_sub[k * plane_sub + c * n_sub + r] = x_data[k * plane + c * n + src];
                }
            }
        }
        let omega_warm = if omega_full.is_empty() {
            None
        } else {
            let picked: Vec<f64> = index[0..n0].iter().map(|&id| omega_full[id]).collect();
            Some(sum_normalize(&picked))
        };
        let lambda_warm = if lambda_full.is_empty() {
            None
        } else {
            Some(lambda_full.clone())
        };
        sdid_point_cov(
            &y_sub, n_sub, t, &x_sub, ncov, n0, t0, zeta_lambda, zeta_omega,
            lambda_intercept, omega_intercept, update_lambda, update_omega, min_decrease,
            max_iter, lambda_warm, omega_warm,
        )
        .0
    };

    let estimates: Vec<f64> = if get_num_threads() <= 1 {
        reps.iter().map(refit).collect()
    } else {
        maybe_par(|| reps.par_iter().map(refit).collect())
    };
    estimates.into_iter().collect()
}

extendr_module! {
    mod covariates;
    fn sdid_estimate_cov_rs;
    fn vcov_estimates_cov_rs;
}
