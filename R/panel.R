#' Convert a long panel to synthdid matrices
#'
#' Reshapes a balanced long panel into the wide matrix layout the estimators
#' require: a units-by-time outcome matrix `Y` with control units first and
#' treated units last, the number of control units `N0`, and the number of
#' pre-treatment periods `T0`.
#'
#' Unlike the reference implementation, columns may be referred to lazily: pass
#' bare column names (e.g. `state`), strings, or positions interchangeably. The
#' panel must be balanced (every unit observed at every time) with simultaneous
#' treatment adoption.
#'
#' @param panel A data frame in long form.
#' @param unit,time,outcome,treatment Column references, given as bare names,
#'   strings, or integer positions. Default to the first four columns.
#' @param covariates Optional time-varying covariate columns, given as a vector
#'   of bare names (`c(price, income)`) or a vector of strings
#'   (`c("price", "income")`) - all of one kind, not a mix.
#' @param cluster Optional time-invariant column reference (bare name, string,
#'   or position) identifying the cluster each unit belongs to. Stored on the
#'   panel and used by [vcov.sdid()] for clustered standard errors.
#' @param treated_last Logical; sort treated units to the last rows of `Y`. If
#'   `FALSE`, rows keep their unit ordering.
#' @param call The environment from which input-validation errors are reported
#'   (advanced; defaults to the caller, so errors point at the calling function).
#' @return An [sdid_panel] object (a list with class `sdid_panel`) holding `Y`
#'   (outcome matrix), `N0`, `T0`, `W` (the treatment indicator matrix in the
#'   same layout as `Y`), and `X` (an `N x T x C` covariate array, `C = 0` when
#'   no covariates are given). Pass it straight to [sdid()].
#' @seealso [sdid()]
#' @export
#' @examples
#' panel_matrices(california_prop99)
#' # Lazy column references also work:
#' panel_matrices(california_prop99, unit = State, time = Year)
panel_matrices <- function(panel, unit = 1, time = 2, outcome = 3, treatment = 4,
                           covariates = NULL, cluster = NULL, treated_last = TRUE,
                           call = rlang::caller_env()) {
  if (!is.data.frame(panel)) {
    cli::cli_abort("{.arg panel} must be a data frame.", call = call)
  }
  unit <- resolve_column(rlang::enquo(unit), panel, "unit", call)
  time <- resolve_column(rlang::enquo(time), panel, "time", call)
  outcome <- resolve_column(rlang::enquo(outcome), panel, "outcome", call)
  treatment <- resolve_column(rlang::enquo(treatment), panel, "treatment", call)
  covariates <- resolve_columns(rlang::enquo(covariates), panel, "covariates", call)
  cluster_q <- rlang::enquo(cluster)
  cluster_name <- if (is.null(rlang::quo_get_expr(cluster_q))) {
    NULL
  } else {
    resolve_column(cluster_q, panel, "cluster", call)
  }

  keep <- c(unit, time, outcome, treatment, covariates, cluster_name)
  panel <- panel[keep]
  if (anyNA(panel)) {
    cli::cli_abort("Missing values in {.arg panel}.", call = call)
  }
  if (length(unique(panel[[treatment]])) == 1) {
    cli::cli_abort("There is no variation in treatment status.", call = call)
  }
  if (!all(panel[[treatment]] %in% c(0, 1))) {
    cli::cli_abort("The treatment status must be coded 0 or 1.", call = call)
  }

  # Factor/date keys become character so they can label matrix dimensions.
  panel <- data.frame(
    lapply(panel, function(col) {
      if (is.factor(col) || inherits(col, "Date")) as.character(col) else col
    }),
    stringsAsFactors = FALSE
  )
  names(panel) <- keep

  val <- as.vector(table(panel[[unit]], panel[[time]]))
  if (any(val > 1)) {
    cli::cli_abort(c(
      "{.arg panel} has duplicated unit-time rows: each unit must appear once per time.",
      "i" = "At least one {.arg unit}/{.arg time} combination occurs more than once."
    ), call = call)
  }
  if (any(val < 1)) {
    cli::cli_abort(c(
      "{.arg panel} must be a balanced panel: one observation per unit and time.",
      "i" = "At least one {.arg unit} is missing an observation for some {.arg time}."
    ), call = call)
  }

  panel <- panel[order(panel[[unit]], panel[[time]]), ]
  num.years <- length(unique(panel[[time]]))
  num.units <- length(unique(panel[[unit]]))
  Y <- matrix(panel[[outcome]], num.units, num.years, byrow = TRUE,
              dimnames = list(unique(panel[[unit]]), unique(panel[[time]])))
  # Coerce treatment to numeric 0/1 so W is a numeric matrix even when the
  # treatment column arrives as a factor or logical (which the lazy column
  # coercion above would otherwise leave as character/logical).
  W <- matrix(as.numeric(panel[[treatment]]), num.units, num.years, byrow = TRUE,
              dimnames = list(unique(panel[[unit]]), unique(panel[[time]])))

  # Per-unit adoption time: first column treated, NA if never treated.
  adopt <- apply(W, 1, function(row) {
    j <- which(row == 1)[1]
    if (length(j) == 0 || is.na(j)) NA_integer_ else as.integer(j)
  })
  # Treatment must be an absorbing state: 0s before adoption, 1s from adoption on.
  absorbing <- vapply(seq_len(nrow(W)), function(i) {
    a <- adopt[i]
    if (is.na(a)) {
      all(W[i, ] == 0)
    } else {
      all(W[i, a:ncol(W)] == 1) && (a == 1 || all(W[i, seq_len(a - 1)] == 0))
    }
  }, logical(1))
  if (!all(absorbing)) {
    cli::cli_abort(c(
      "Treatment must be an absorbing state (once treated, always treated).",
      "i" = "At least one unit's {.arg treatment} indicator is non-monotonic (switches off, or toggles)."
    ), call = call)
  }

  treated.adopt <- adopt[!is.na(adopt)]
  if (length(treated.adopt) == 0) {
    cli::cli_abort("No treated units: {.arg treatment} is never 1.", call = call)
  }
  cohorts <- sort(unique(treated.adopt))
  if (cohorts[1] < 2) {
    cli::cli_abort("A treated unit adopts in the first period, leaving no pre-treatment period.", call = call)
  }
  N0 <- sum(is.na(adopt))
  if (N0 < 1) {
    cli::cli_abort("No never-treated control units to act as donors.", call = call)
  }
  staggered <- length(cohorts) > 1

  # Controls (never-treated) first, then treated by adoption time then label.
  unit.order <- if (treated_last) order(!is.na(adopt), adopt, rownames(Y)) else seq_len(nrow(Y))
  adopt <- adopt[unit.order]

  X <- array(0, dim = c(num.units, num.years, length(covariates)),
             dimnames = list(unique(panel[[unit]]), unique(panel[[time]]),
                             if (length(covariates)) covariates else NULL))
  for (k in seq_along(covariates)) {
    X[, , k] <- matrix(panel[[covariates[k]]], num.units, num.years, byrow = TRUE)
  }

  clust <- NULL
  if (!is.null(cluster_name)) {
    cm <- matrix(panel[[cluster_name]], num.units, num.years, byrow = TRUE)
    if (!all(apply(cm, 1, function(r) length(unique(r)) == 1))) {
      cli::cli_abort("{.arg cluster} must be constant within each unit (time-invariant).", call = call)
    }
    clust <- cm[, 1][unit.order]
  }

  if (staggered) {
    yrs <- colnames(Y)[cohorts]
    cli::cli_alert_info(
      "Staggered adoption detected: {length(treated.adopt)} treated unit{?s} across \\
       {length(cohorts)} adoption time{?s} ({yrs[1]}\u2013{yrs[length(yrs)]})."
    )
  }

  structure(
    list(
      Y = Y[unit.order, ], N0 = N0,
      T0 = if (staggered) NA_integer_ else cohorts[1] - 1L,
      W = W[unit.order, ], X = X[unit.order, , , drop = FALSE],
      adopt = adopt, cohorts = cohorts, staggered = staggered, cluster = clust
    ),
    class = "sdid_panel"
  )
}

#' The sdid_panel object
#'
#' [panel_matrices()] returns an `sdid_panel`: the wide matrices a synthdid fit
#' needs, bundled so they print clearly and pipe straight into [sdid()]. It is a
#' list with elements `Y` (outcome matrix, controls first and treated last),
#' `N0`, `T0`, `W` (treatment indicators), and `X` (covariate array).
#'
#' @param x An `sdid_panel`.
#' @param ... Ignored.
#' @return `x`, invisibly (for `print`).
#' @name sdid_panel
NULL

#' @rdname sdid_panel
#' @method print sdid_panel
#' @export
print.sdid_panel <- function(x, ...) {
  N <- nrow(x$Y)
  T <- ncol(x$Y)
  ncov <- dim(x$X)[3]
  lines <- cli::cli_fmt({
    cli::cli_rule(left = "{.strong sdid panel}")
    cli::cli_dl(c(
      "Units" = "{N} ({x$N0} control, {N - x$N0} treated)",
      "Periods" = "{T} ({x$T0} pre, {T - x$T0} post)",
      "Covariates" = "{ncov}"
    ))
  })
  cat(lines, sep = "\n")
  cat("\n")
  invisible(x)
}

# Resolve a lazily-captured column reference (bare name, string, or position)
# to a column name string, validating it exists in `panel`.
resolve_column <- function(quo, panel, arg, call = rlang::caller_env()) {
  expr <- rlang::quo_get_expr(quo)
  name <- if (is.numeric(expr)) {
    if (expr < 1 || expr > ncol(panel)) {
      cli::cli_abort("Column position {expr} for {.arg {arg}} is out of range.", call = call)
    }
    colnames(panel)[expr]
  } else if (is.character(expr)) {
    expr
  } else {
    rlang::as_name(quo)
  }
  if (!name %in% colnames(panel)) {
    cli::cli_abort("Column {.val {name}} for {.arg {arg}} not found in {.arg panel}.", call = call)
  }
  name
}

# Resolve a vector of column references for covariates: either all bare names
# (`c(price, income)`) or all strings (`c("price", "income")`), not a mix.
# Returns a (possibly empty) character vector of validated column names.
resolve_columns <- function(quo, panel, arg = "covariates", call = rlang::caller_env()) {
  expr <- rlang::quo_get_expr(quo)
  if (is.null(expr)) {
    return(character(0))
  }
  args <- if (rlang::is_call(expr, "c")) rlang::call_args(expr) else list(expr)
  if (length(args) == 0) {
    return(character(0))
  }

  is_sym <- vapply(args, rlang::is_symbol, logical(1))
  is_str <- vapply(args, function(a) is.character(a) && length(a) == 1L, logical(1))
  if (!(all(is_sym) || all(is_str))) {
    cli::cli_abort(c(
      "{.arg {arg}} must be all bare names or all strings, not a mix.",
      "i" = 'e.g. {.code c(price, income)} or {.code c("price", "income")}.'
    ), call = call)
  }

  names <- if (all(is_sym)) vapply(args, rlang::as_string, character(1)) else unlist(args)
  missing <- setdiff(names, colnames(panel))
  if (length(missing)) {
    cli::cli_abort("Column{?s} {.val {missing}} for {.arg {arg}} not found in {.arg panel}.", call = call)
  }
  names
}
