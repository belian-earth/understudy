//! Variance refit driver. The three variance methods (bootstrap, jackknife,
//! placebo) differ only in the row-index sets they refit on, the per-replication
//! control count, and whether weights are re-solved. R draws the index sets
//! (preserving `set.seed` parity with the reference implementation) and this
//! driver refits each one, in parallel via rayon.

use extendr_api::prelude::*;
use rayon::prelude::*;

use crate::estimate::{opt_vec, sdid_point, sum_normalize, EstOpts};
use crate::threading::{get_num_threads, maybe_par};

/// Refit a batch of resampled index sets and return one estimate per set.
///
/// For each replication, rows of `y` are gathered in the given (0-based) order,
/// the first `n0` rows are treated as controls, the omega warm start is taken
/// from `omega_full` at those first `n0` index positions (then renormalised),
/// and lambda warms from `lambda_full`. When the update flags are false the
/// warm weights are used directly (the fixed-weights jackknife).
/// @noRd
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn vcov_estimates_rs(
    y: RMatrix<f64>,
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
    max_iter_pre: i32,
    sparsify: bool,
) -> Doubles {
    let n = y.nrows();
    let t = y.ncols();
    let t0 = t0 as usize;
    // Copy out of extendr types so the parallel section touches only Send data.
    let y_data: Vec<f64> = y.data().to_vec();
    let lambda_full = opt_vec(&lambda_full).unwrap_or_default();
    let omega_full = opt_vec(&omega_full).unwrap_or_default();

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
        // Gather resampled rows (all columns), column-major.
        let mut y_sub = vec![0.0f64; n_sub * t];
        for c in 0..t {
            for (r, &src) in index.iter().enumerate() {
                y_sub[c * n_sub + r] = y_data[c * n + src];
            }
        }
        // Warm starts: omega from the first n0 sampled rows, lambda unchanged.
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
        sdid_point(&y_sub, n_sub, t, n0, t0, &opts, lambda_warm, omega_warm).estimate
    };

    let estimates: Vec<f64> = if get_num_threads() <= 1 {
        reps.iter().map(refit).collect()
    } else {
        maybe_par(|| reps.par_iter().map(refit).collect())
    };

    estimates.into_iter().collect()
}

/// Refit a batch of resampled index sets and return the per-period treated and
/// synthetic-control trajectories for each set (for pointwise uncertainty).
///
/// Same resampling contract as [`vcov_estimates_rs`]. For each replication the
/// solved weights are used to build the counterfactual exactly as `sdid_paths`
/// does in R: the treated average path, and the omega-weighted control path
/// shifted by the lambda-weighted pre-period DiD baseline. Returns two flat,
/// replication-major vectors (each `reps * t`) plus `t`, reshaped to `reps x t`
/// in R. No-covariate path only.
/// @noRd
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn vcov_paths_rs(
    y: RMatrix<f64>,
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
    max_iter_pre: i32,
    sparsify: bool,
) -> List {
    let n = y.nrows();
    let t = y.ncols();
    let t0 = t0 as usize;
    let y_data: Vec<f64> = y.data().to_vec();
    let lambda_full = opt_vec(&lambda_full).unwrap_or_default();
    let omega_full = opt_vec(&omega_full).unwrap_or_default();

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

    // Per replication: (treated path, synthetic path), each length t.
    let refit = |(index, n0): &(Vec<usize>, usize)| -> (Vec<f64>, Vec<f64>) {
        let n_sub = index.len();
        let n0 = *n0;
        let n1 = n_sub - n0;
        let mut y_sub = vec![0.0f64; n_sub * t];
        for c in 0..t {
            for (r, &src) in index.iter().enumerate() {
                y_sub[c * n_sub + r] = y_data[c * n + src];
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
        let res = sdid_point(&y_sub, n_sub, t, n0, t0, &opts, lambda_warm, omega_warm);

        let mut treated = vec![0.0f64; t];
        let mut synth = vec![0.0f64; t];
        for c in 0..t {
            let off = c * n_sub;
            let mut tr = 0.0;
            for r in n0..n_sub {
                tr += y_sub[off + r];
            }
            treated[c] = tr / n1 as f64;
            let mut s = 0.0;
            for r in 0..n0 {
                s += res.omega[r] * y_sub[off + r];
            }
            synth[c] = s;
        }
        // DiD baseline shift: align synthetic to the treated pre-period level.
        let mut dt = 0.0;
        let mut ds = 0.0;
        for c in 0..t0 {
            dt += res.lambda[c] * treated[c];
            ds += res.lambda[c] * synth[c];
        }
        let delta = dt - ds;
        for s in synth.iter_mut() {
            *s += delta;
        }
        (treated, synth)
    };

    let results: Vec<(Vec<f64>, Vec<f64>)> = if get_num_threads() <= 1 {
        reps.iter().map(refit).collect()
    } else {
        maybe_par(|| reps.par_iter().map(refit).collect())
    };

    let mut treated_flat = Vec::with_capacity(reps.len() * t);
    let mut synth_flat = Vec::with_capacity(reps.len() * t);
    for (tr, sy) in &results {
        treated_flat.extend_from_slice(tr);
        synth_flat.extend_from_slice(sy);
    }
    list!(treated = treated_flat, synthetic = synth_flat, t = t as i32)
}

extendr_module! {
    mod vcov;
    fn vcov_estimates_rs;
    fn vcov_paths_rs;
}
