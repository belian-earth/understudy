use extendr_api::prelude::*;

mod covariates;
mod estimate;
mod solver;
mod threading;
mod vcov;

// Macro to generate exports.
// This ensures exported functions are registered with R.
// See corresponding C code in `entrypoint.c`.
extendr_module! {
    mod understudy;
    use solver;
    use estimate;
    use covariates;
    use threading;
    use vcov;
}
