//! Synthetic difference-in-differences point estimate pipeline.
//!
//! Port of the no-covariate path of `synthdid_estimate` (R/synthdid.R):
//! collapse the panel, solve unit/time weights with the two-pass sparsify
//! warm start, then contract. This is the single source of truth used both by
//! the main estimator (`sdid_estimate_rs`) and the variance refit driver
//! (vcov.rs).

use extendr_api::prelude::*;

use crate::solver::sc_weight_fw_core;

/// Solver/estimation options shared by the main estimate and refits.
#[derive(Clone)]
pub(crate) struct EstOpts {
    pub zeta_lambda: f64,
    pub zeta_omega: f64,
    pub lambda_intercept: bool,
    pub omega_intercept: bool,
    pub update_lambda: bool,
    pub update_omega: bool,
    pub min_decrease: f64,
    pub max_iter: usize,
    pub max_iter_pre: usize,
    pub sparsify: bool,
}

/// Result of a single point estimate.
pub(crate) struct EstResult {
    pub estimate: f64,
    pub omega: Vec<f64>,
    pub lambda: Vec<f64>,
    pub lambda_vals: Vec<f64>,
    pub omega_vals: Vec<f64>,
}

/// Zero weights at or below a quarter of the maximum, then renormalise.
/// Port of synthdid's `sparsify_function`.
fn sparsify_vec(v: &[f64]) -> Vec<f64> {
    let max = v.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let cut = max / 4.0;
    let kept: Vec<f64> = v.iter().map(|&x| if x <= cut { 0.0 } else { x }).collect();
    let s: f64 = kept.iter().sum();
    kept.iter().map(|x| x / s).collect()
}

/// Normalise to sum one; uniform if the input sums to zero.
/// Port of synthdid's `sum_normalize`.
pub(crate) fn sum_normalize(x: &[f64]) -> Vec<f64> {
    let s: f64 = x.iter().sum();
    if s != 0.0 {
        x.iter().map(|v| v / s).collect()
    } else {
        vec![1.0 / x.len() as f64; x.len()]
    }
}

/// Collapse `Y` (column-major `n x t`) to an `(n0+1) x (t0+1)` block by
/// averaging the trailing treated rows and post-treatment columns.
/// Port of synthdid's `collapsed.form`. Returns column-major data.
pub(crate) fn collapsed_form(y: &[f64], n: usize, t: usize, n0: usize, t0: usize) -> Vec<f64> {
    let n1 = n - n0;
    let t1 = t - t0;
    let rows = n0 + 1;
    let cols = t0 + 1;
    let at = |r: usize, c: usize| y[c * n + r];
    let mut out = vec![0.0f64; rows * cols];
    let mut put = |r: usize, c: usize, v: f64| out[c * rows + r] = v;

    // Top-left control / pre block.
    for c in 0..t0 {
        for r in 0..n0 {
            put(r, c, at(r, c));
        }
    }
    // Right column: control rows, mean over post-treatment periods.
    for r in 0..n0 {
        let mean = (t0..t).map(|c| at(r, c)).sum::<f64>() / t1 as f64;
        put(r, t0, mean);
    }
    // Bottom row: treated rows, mean over each pre-treatment period.
    for c in 0..t0 {
        let mean = (n0..n).map(|r| at(r, c)).sum::<f64>() / n1 as f64;
        put(n0, c, mean);
    }
    // Bottom-right: mean over the treated post-treatment block.
    let mut s = 0.0;
    for c in t0..t {
        for r in n0..n {
            s += at(r, c);
        }
    }
    put(n0, t0, s / (n1 * t1) as f64);
    out
}

/// Two-pass Frank-Wolfe solve with optional sparsify warm start.
fn solve_weights(
    data: &[f64],
    nrows: usize,
    ncols: usize,
    zeta: f64,
    intercept: bool,
    warm: Vec<f64>,
    opts: &EstOpts,
) -> (Vec<f64>, Vec<f64>) {
    if opts.sparsify {
        let (w1, _) = sc_weight_fw_core(
            data, nrows, ncols, zeta, intercept, warm, opts.min_decrease, opts.max_iter_pre,
        );
        let init = sparsify_vec(&w1);
        sc_weight_fw_core(
            data, nrows, ncols, zeta, intercept, init, opts.min_decrease, opts.max_iter,
        )
    } else {
        sc_weight_fw_core(
            data, nrows, ncols, zeta, intercept, warm, opts.min_decrease, opts.max_iter,
        )
    }
}

/// Compute one SDID point estimate. Warm starts default to uniform weights;
/// when the corresponding `update_*` flag is false the warm vector is used
/// directly without solving.
pub(crate) fn sdid_point(
    y: &[f64],
    n: usize,
    t: usize,
    n0: usize,
    t0: usize,
    opts: &EstOpts,
    lambda_warm: Option<Vec<f64>>,
    omega_warm: Option<Vec<f64>>,
) -> EstResult {
    let n1 = n - n0;
    let t1 = t - t0;
    let rows = n0 + 1;

    let yc = collapsed_form(y, n, t, n0, t0);

    // lambda problem: rows 0..n0 of Yc, all t0+1 columns.
    let mut lam_sub = vec![0.0f64; n0 * (t0 + 1)];
    for c in 0..=t0 {
        for r in 0..n0 {
            lam_sub[c * n0 + r] = yc[c * rows + r];
        }
    }
    let (lambda, lambda_vals) = if opts.update_lambda {
        let warm = lambda_warm.unwrap_or_else(|| vec![1.0 / t0 as f64; t0]);
        solve_weights(&lam_sub, n0, t0 + 1, opts.zeta_lambda, opts.lambda_intercept, warm, opts)
    } else {
        (lambda_warm.expect("lambda weights required when update_lambda is false"), Vec::new())
    };

    // omega problem: transpose of Yc[, 0..t0] -> t0 x (n0+1).
    let mut om_in = vec![0.0f64; t0 * rows];
    for j in 0..rows {
        for i in 0..t0 {
            om_in[j * t0 + i] = yc[i * rows + j];
        }
    }
    let (omega, omega_vals) = if opts.update_omega {
        let warm = omega_warm.unwrap_or_else(|| vec![1.0 / n0 as f64; n0]);
        solve_weights(&om_in, t0, n0 + 1, opts.zeta_omega, opts.omega_intercept, warm, opts)
    } else {
        (omega_warm.expect("omega weights required when update_omega is false"), Vec::new())
    };

    // estimate = [-omega; 1/N1]' Y [-lambda; 1/T1]
    // Right-multiply first: yv = Y %*% [-lambda; 1/T1], then contract with the row weights.
    let colvec: Vec<f64> = (0..t)
        .map(|c| if c < t0 { -lambda[c] } else { 1.0 / t1 as f64 })
        .collect();
    let mut yv = vec![0.0f64; n];
    for c in 0..t {
        let cc = colvec[c];
        let off = c * n;
        for r in 0..n {
            yv[r] += y[off + r] * cc;
        }
    }
    let estimate: f64 = (0..n)
        .map(|r| {
            let rw = if r < n0 { -omega[r] } else { 1.0 / n1 as f64 };
            rw * yv[r]
        })
        .sum();

    EstResult { estimate, omega, lambda, lambda_vals, omega_vals }
}

/// SDID point estimate (extendr entry point). Empty warm-start vectors mean
/// "use the uniform default / solve from scratch".
/// @noRd
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn sdid_estimate_rs(
    y: RMatrix<f64>,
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
    max_iter_pre: i32,
    sparsify: bool,
    lambda_warm: Doubles,
    omega_warm: Doubles,
) -> List {
    let opts = EstOpts {
        zeta_lambda,
        zeta_omega,
        lambda_intercept,
        omega_intercept,
        update_lambda,
        update_omega,
        min_decrease,
        max_iter: max_iter.max(0) as usize,
        max_iter_pre: max_iter_pre.max(0) as usize,
        sparsify,
    };
    let lam = opt_vec(&lambda_warm);
    let om = opt_vec(&omega_warm);
    let r = sdid_point(
        y.data(), y.nrows(), y.ncols(), n0 as usize, t0 as usize, &opts, lam, om,
    );
    list!(
        estimate = r.estimate,
        omega = r.omega,
        lambda = r.lambda,
        lambda_vals = r.lambda_vals,
        omega_vals = r.omega_vals
    )
}

/// Convert an extendr `Doubles` to `Option<Vec<f64>>`, treating empty as None.
pub(crate) fn opt_vec(d: &Doubles) -> Option<Vec<f64>> {
    if d.len() == 0 {
        None
    } else {
        Some(d.iter().map(|x| x.inner()).collect())
    }
}

extendr_module! {
    mod estimate;
    fn sdid_estimate_rs;
}
