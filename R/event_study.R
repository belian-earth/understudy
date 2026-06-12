# Event-study (dynamic) effects. Reuses the per-cohort block fits already stored
# on a staggered sdid (and the single block of an ordinary fit): sdid_paths()
# gives each cohort's per-calendar-period gap, which is relabelled to event time
# e = calendar - adoption and aggregated across cohorts.

# Per-cohort event-time gaps: a list with one entry per cohort, each
# list(event_time, gap, weight). One entry for a single-block fit (adoption at
# T0 + 1), one per adoption cohort for a staggered fit.
es_cohorts <- function(object) {
  if (isTRUE(attr(object, "staggered"))) {
    lapply(attr(object, "blocks"), function(b) {
      p <- sdid_paths(b$fit)
      list(
        event_time = seq_along(p$treated) - b$cohort,
        gap = p$treated - p$synthetic,
        weight = b$n_treated
      )
    })
  } else {
    setup <- attr(object, "setup")
    p <- sdid_paths(object)
    list(list(
      event_time = seq_along(p$treated) - (setup$T0 + 1L),
      gap = p$treated - p$synthetic,
      weight = nrow(setup$Y) - setup$N0
    ))
  }
}

#' Event-study (dynamic) treatment effects
#'
#' Treatment effects by *event time* (periods relative to each cohort's first
#' treated period, `e = 0`), aggregated across adoption cohorts. Where the
#' overall ATT from [sdid()] is a single number averaged over time, the event
#' study traces how the effect evolves after adoption (build-up, fade-out) and
#' shows the pre-treatment path (`e < 0`), which should sit near zero if the
#' synthetic control is credible.
#'
#' It works for both a single-adoption (block) fit, where event time is just
#' calendar time shifted to the treatment date, and a staggered fit, where each
#' cohort's per-period gap is aligned to its own adoption and then pooled. At
#' each event time the cohort gaps are averaged with weights equal to the number
#' of treated units in the cohort. Because cohorts span different event-time
#' ranges, the set of contributing cohorts changes across `e`; `n_cohorts` and
#' `n_treated` record the composition at each point, and `balanced = TRUE`
#' restricts to the event times that all cohorts observe.
#'
#' With `conf.int = TRUE`, conformal bands are added (Chernozhukov, Wuthrich &
#' Zhu 2021): the pre-event estimates (`e < 0`, where the true effect is zero)
#' are the reference distribution against which the post-event effects are
#' tested, giving `.conf.low`, `.conf.high`, and a per-event `.p.value`. This is
#' the credibility picture: pre-event intervals should straddle zero, and a
#' post-event interval clear of zero is a detected effect. `score = "absolute"`
#' gives symmetric bands, `"signed"` asymmetric ones. (For the studentized
#' per-period band on a single-block fit, use [augment.sdid()]; a per-event scale
#' is not well defined once cohorts are pooled.)
#'
#' @param object A `sdid` fit (block or staggered).
#' @param balanced Logical; keep only event times observed by every cohort.
#' @param conf.int Logical; add conformal `.conf.low`, `.conf.high`, `.p.value`.
#' @param conf.level Confidence level for the bands.
#' @param score Conformity score, `"absolute"` (default) or `"signed"`.
#' @return A tibble of class `event_study` with `event_time`, `estimate`
#'   (the dynamic effect `ATT(e)`), `n_cohorts`, `n_treated`, and, when
#'   `conf.int = TRUE`, `.conf.low`, `.conf.high`, `.p.value`.
#' @references Chernozhukov, Wuthrich, Zhu (2021). "An Exact and Robust Conformal
#'   Inference Method for Counterfactual and Synthetic Controls." JASA.
#' @seealso [sdid()], [augment.sdid()], [conformal_test()]
#' @export
#' @examples
#' e <- sdid(california_prop99, outcome = PacksPerCapita, unit = State,
#'           time = Year, treatment = treated)
#' event_study(e)
event_study <- function(object, balanced = FALSE, conf.int = FALSE,
                        conf.level = 0.95, score = c("absolute", "signed")) {
  if (!inherits(object, "sdid")) {
    cli::cli_abort("{.arg object} must be an {.cls sdid} fit.")
  }
  score <- rlang::arg_match(score)
  cohorts <- es_cohorts(object)
  ev_list <- lapply(cohorts, `[[`, "event_time")
  all_e <- if (balanced) {
    e <- sort(Reduce(intersect, ev_list))
    if (!length(e)) {
      cli::cli_abort("No event times are observed by every cohort; use {.code balanced = FALSE}.")
    }
    e
  } else {
    sort(unique(unlist(ev_list)))
  }

  rows <- lapply(all_e, function(e) {
    idx <- vapply(cohorts, function(c) match(e, c$event_time), integer(1))
    has <- !is.na(idx)
    g <- mapply(function(c, i) c$gap[i], cohorts[has], idx[has])
    w <- vapply(cohorts[has], `[[`, numeric(1), "weight")
    data.frame(
      event_time = e, estimate = sum(w * g) / sum(w),
      n_cohorts = sum(has), n_treated = sum(w)
    )
  })

  out <- tibble::as_tibble(do.call(rbind, rows))

  if (conf.int) {
    ref <- out$estimate[out$event_time < 0]
    if (length(ref) < 2) {
      cli::cli_abort(
        "Conformal event-study bands need at least 2 pre-event times (e < 0); have {length(ref)}."
      )
    }
    qtype <- if (score == "signed") "signed" else "absolute"
    off <- conformal_offsets(ref, conf.level, qtype)
    half <- (off$upper - off$lower) / 2
    loo <- vapply(seq_along(ref), function(i) {
      o <- conformal_offsets(ref[-i], conf.level, qtype)
      (o$upper - o$lower) / 2
    }, numeric(1))
    loo_sensitivity <- if (half > 0) max(abs(loo - half)) / half else NA_real_
    if (!off$achievable) {
      cli::cli_warn(c(
        "Requested {.val {conf.level}} is not achievable with {length(ref)} pre-event time{?s}.",
        "i" = "Widest exact level is {.val {round(off$level_achieved, 3)}}; returning that."
      ))
    }
    if (off$support <= 2) {
      cli::cli_warn(c(
        "Event-study bands rest on only {off$support} pre-event residual{?s}.",
        "i" = "Sensitive to a single point (leave-one-out width sensitivity \\
               {.val {round(loo_sensitivity, 2)}}); treat the width as unstable."
      ))
    }
    out$.conf.low <- out$estimate + off$lower
    out$.conf.high <- out$estimate + off$upper
    out$.p.value <- conformal_pvalues(out$estimate, ref, qtype)
    attr(out, "conformal") <- list(
      method = "conformal", score = score,
      level_requested = off$level_requested, level_achieved = off$level_achieved,
      support = off$support, loo_sensitivity = loo_sensitivity, n_ref = length(ref)
    )
  }

  class(out) <- c("event_study", class(out))
  attr(out, "estimator") <- attr(object, "estimator")
  out
}

#' @rdname event_study
#' @param x An `event_study`.
#' @param ... Passed to the underlying plot call.
#' @method plot event_study
#' @export
plot.event_study <- function(x, ...) {
  df <- as.data.frame(x)
  has_ci <- all(c(".conf.low", ".conf.high") %in% names(df))
  ylim <- if (has_ci) {
    range(df$.conf.low, df$.conf.high, 0)
  } else {
    range(df$estimate, 0)
  }
  graphics::plot(
    df$event_time, df$estimate, type = "b", pch = 19, ylim = ylim,
    main = "Event study", ylab = "Effect",
    xlab = "Event time (periods from adoption)", ...
  )
  if (has_ci) {
    graphics::arrows(
      df$event_time, df$.conf.low, df$event_time, df$.conf.high,
      angle = 90, code = 3, length = 0.03, col = "grey60"
    )
  }
  graphics::abline(h = 0, lty = 2, col = "grey50")
  graphics::abline(v = -0.5, lty = 3, col = "grey50") # onset, between e = -1 and 0
  invisible(x)
}
