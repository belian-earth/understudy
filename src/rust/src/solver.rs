//! Frank-Wolfe solver for synthetic-control weights.
//!
//! Faithful port of `fw.step` and `sc.weight.fw` from the `synthdid` R package
//! (R/solver.R). Matrix-vector products use faer, which dispatches to AVX/FMA
//! at runtime (portable, vectorised). The one optimisation over the reference:
//! the objective's residual is obtained from `ax + step * d_err` rather than a
//! second matvec, since `A %*% lambda_new == A %*% lambda + step * A %*% d.x`
//! and `A %*% d.x == d_err` (already formed for the line search). The gradient
//! still uses a freshly computed `ax`, so the Frank-Wolfe path - and therefore
//! the weights - are unchanged; only the (stopping-only) objective is affected.
//!
//! `sc_weight_fw_core` is reused by the estimate pipeline (estimate.rs) and the
//! variance driver (vcov.rs); `sc_weight_fw_rs` is a thin extendr wrapper kept
//! for solver-level parity tests.

use extendr_api::prelude::*;
use faer::{Col, MatRef};

/// Matrix-vector product `A %*% x` for a column-major `MatRef`.
fn matvec(a: MatRef<'_, f64>, x: &[f64]) -> Vec<f64> {
    let xc = Col::<f64>::from_fn(a.ncols(), |i| x[i]);
    let y = a * xc.as_ref();
    (0..a.nrows()).map(|i| y[i]).collect()
}

/// Transposed matrix-vector product `t(A) %*% r` for a column-major `MatRef`.
fn tmatvec(a: MatRef<'_, f64>, r: &[f64]) -> Vec<f64> {
    let rc = Col::<f64>::from_fn(a.nrows(), |i| r[i]);
    let y = a.transpose() * rc.as_ref();
    (0..a.ncols()).map(|i| y[i]).collect()
}

/// Index of the first minimum, matching R's `which.min` tie-breaking.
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

/// Column-demean a column-major matrix (R: `apply(Y, 2, \(c) c - mean(c))`).
fn demean_columns(data: &[f64], nrows: usize, ncols: usize) -> Vec<f64> {
    let mut out = data.to_vec();
    for c in 0..ncols {
        let off = c * nrows;
        let mean = out[off..off + nrows].iter().sum::<f64>() / nrows as f64;
        for r in 0..nrows {
            out[off + r] -= mean;
        }
    }
    out
}

/// Core Frank-Wolfe solver (no extendr types). `y_data` is a column-major
/// `nrows x ncols` block whose final column is the target; returns the weight
/// vector (length `ncols - 1`) and the objective trajectory.
pub(crate) fn sc_weight_fw_core(
    y_data: &[f64],
    nrows: usize,
    ncols: usize,
    zeta: f64,
    intercept: bool,
    mut lambda: Vec<f64>,
    min_decrease: f64,
    max_iter: usize,
) -> (Vec<f64>, Vec<f64>) {
    let n0 = nrows;
    let t0 = ncols - 1;

    let ydm = if intercept {
        demean_columns(y_data, nrows, ncols)
    } else {
        y_data.to_vec()
    };
    let a = MatRef::from_column_major_slice(&ydm[0..t0 * n0], n0, t0);
    let b = &ydm[t0 * n0..ncols * n0];

    let eta = n0 as f64 * zeta * zeta;
    let md2 = min_decrease * min_decrease;
    let mut vals: Vec<f64> = Vec::new();

    loop {
        let t = vals.len();
        if t >= max_iter {
            break;
        }
        if !(t < 2 || vals[t - 2] - vals[t - 1] > md2) {
            break;
        }

        // Gradient: half.grad = t(Ax - b) %*% A + eta * x   (Ax fresh, as in the reference)
        let ax = matvec(a, &lambda);
        let resid: Vec<f64> = (0..n0).map(|i| ax[i] - b[i]).collect();
        let mut half_grad = tmatvec(a, &resid);
        for j in 0..t0 {
            half_grad[j] += eta * lambda[j];
        }

        let i = which_min(&half_grad);

        // d.x = -x with d.x[i] = 1 - x[i]; num = -(half.grad . d.x); track ||d.x||^2.
        let mut num = 0.0f64;
        let mut dx_sq = 0.0f64;
        for j in 0..t0 {
            let dxj = if j == i { 1.0 - lambda[j] } else { -lambda[j] };
            num -= half_grad[j] * dxj;
            dx_sq += dxj * dxj;
        }
        // d.err = A[, i] - Ax  (also equals A %*% d.x, used below to advance ax)
        let d_err: Vec<f64> = (0..n0).map(|r| a[(r, i)] - ax[r]).collect();

        let mut step = 0.0f64;
        if dx_sq != 0.0 {
            let derr_sq: f64 = d_err.iter().map(|v| v * v).sum();
            let den = derr_sq + eta * dx_sq;
            step = (num / den).clamp(0.0, 1.0);
            for j in 0..t0 {
                let dxj = if j == i { 1.0 - lambda[j] } else { -lambda[j] };
                lambda[j] += step * dxj;
            }
        }

        // Objective: err = A %*% lambda_new - b = (ax + step * d_err) - b. No second matvec.
        let sse: f64 = (0..n0)
            .map(|r| {
                let e = ax[r] + step * d_err[r] - b[r];
                e * e
            })
            .sum();
        let l2: f64 = lambda.iter().map(|v| v * v).sum();
        vals.push(zeta * zeta * l2 + sse / n0 as f64);
    }

    (lambda, vals)
}

/// Frank-Wolfe synthetic-control weight solver (extendr entry point).
/// @noRd
/// @keywords internal
#[extendr]
fn sc_weight_fw_rs(
    y: RMatrix<f64>,
    zeta: f64,
    intercept: bool,
    lambda_init: Doubles,
    min_decrease: f64,
    max_iter: i32,
) -> List {
    let lambda: Vec<f64> = lambda_init.iter().map(|d| d.inner()).collect();
    let (lambda, vals) = sc_weight_fw_core(
        y.data(),
        y.nrows(),
        y.ncols(),
        zeta,
        intercept,
        lambda,
        min_decrease,
        max_iter.max(0) as usize,
    );
    list!(lambda = lambda, vals = vals)
}

extendr_module! {
    mod solver;
    fn sc_weight_fw_rs;
}
