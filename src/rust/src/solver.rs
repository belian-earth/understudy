//! Frank-Wolfe solver for synthetic-control weights.
//!
//! Faithful port of `fw.step` and `sc.weight.fw` from the `synthdid` R package
//! (R/solver.R). The matrix-vector kernels are hand-written as zipped-slice
//! iterators (bounds-check free) and compiled twice: once for AVX2+FMA, once at
//! baseline, with the caller dispatching on the CPU at runtime. This matches a
//! tuned BLAS gemv on these small matrices without `target-cpu=native` and
//! without a linear-algebra dependency. The one optimisation over the reference:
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

// Matrix-vector kernels. The loop bodies are written so the inner loop is
// contiguous and autovectorisable; the `*_kernel` functions are compiled once
// for AVX2+FMA and once at baseline, and `matvec`/`tmatvec` dispatch on the
// CPU's features at runtime (portable, no `target-cpu=native`). On non-x86 the
// baseline path is used (aarch64 already has NEON enabled by default).

/// `A %*% x` for a column-major `n x m` block. Column-outer / row-inner so the
/// inner loop is an axpy; slicing both sides to equal length lets the compiler
/// drop bounds checks and vectorise (AVX/FMA under the feature-gated callers).
#[inline(always)]
fn matvec_kernel(a: &[f64], n: usize, m: usize, x: &[f64], out: &mut [f64]) {
    out.fill(0.0);
    for c in 0..m {
        let xc = x[c];
        let col = &a[c * n..c * n + n];
        for (o, &av) in out.iter_mut().zip(col) {
            *o += av * xc;
        }
    }
}

/// `t(A) %*% r` for a column-major `n x m` block; each output is a contiguous
/// dot product (vectorised as an FMA reduction).
#[inline(always)]
fn tmatvec_kernel(a: &[f64], n: usize, m: usize, r: &[f64], out: &mut [f64]) {
    for (j, o) in out.iter_mut().enumerate() {
        let col = &a[j * n..j * n + n];
        *o = col.iter().zip(r).map(|(&av, &rv)| av * rv).sum();
    }
    let _ = m; // `m` equals `out.len()`; kept for signature symmetry with matvec.
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
unsafe fn matvec_avx(a: &[f64], n: usize, m: usize, x: &[f64], out: &mut [f64]) {
    matvec_kernel(a, n, m, x, out);
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
unsafe fn tmatvec_avx(a: &[f64], n: usize, m: usize, r: &[f64], out: &mut [f64]) {
    tmatvec_kernel(a, n, m, r, out);
}

/// Matrix-vector product `A %*% x` for a column-major `n x m` block.
fn matvec(a: &[f64], n: usize, m: usize, x: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0f64; n];
    #[cfg(target_arch = "x86_64")]
    {
        if is_x86_feature_detected!("avx2") && is_x86_feature_detected!("fma") {
            unsafe { matvec_avx(a, n, m, x, &mut out) };
            return out;
        }
    }
    matvec_kernel(a, n, m, x, &mut out);
    out
}

/// Transposed product `t(A) %*% r` for a column-major `n x m` block; length `m`.
fn tmatvec(a: &[f64], n: usize, m: usize, r: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0f64; m];
    #[cfg(target_arch = "x86_64")]
    {
        if is_x86_feature_detected!("avx2") && is_x86_feature_detected!("fma") {
            unsafe { tmatvec_avx(a, n, m, r, &mut out) };
            return out;
        }
    }
    tmatvec_kernel(a, n, m, r, &mut out);
    out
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
    let a = &ydm[0..t0 * n0];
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
        let ax = matvec(a, n0, t0, &lambda);
        let resid: Vec<f64> = (0..n0).map(|i| ax[i] - b[i]).collect();
        let mut half_grad = tmatvec(a, n0, t0, &resid);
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
        let d_err: Vec<f64> = (0..n0).map(|r| a[i * n0 + r] - ax[r]).collect();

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
