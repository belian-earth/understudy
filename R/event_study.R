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
#' @param object A `sdid` fit (block or staggered).
#' @param balanced Logical; keep only event times observed by every cohort.
#' @return A tibble of class `event_study` with `event_time`, `estimate`
#'   (the dynamic effect `ATT(e)`), `n_cohorts`, and `n_treated`.
#' @seealso [sdid()], [augment.sdid()]
#' @export
#' @examples
#' e <- sdid(california_prop99, outcome = PacksPerCapita, unit = State,
#'           time = Year, treatment = treated)
#' event_study(e)
event_study <- function(object, balanced = FALSE) {
  if (!inherits(object, "sdid")) {
    cli::cli_abort("{.arg object} must be an {.cls sdid} fit.")
  }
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
  tinyplot::tinyplot(
    estimate ~ event_time, data = as.data.frame(x), type = "b",
    main = "Event study", ylab = "Effect",
    xlab = "Event time (periods from adoption)", ...
  )
  graphics::abline(h = 0, lty = 2, col = "grey50")
  graphics::abline(v = -0.5, lty = 3, col = "grey50") # onset, between e = -1 and 0
  invisible(x)
}
