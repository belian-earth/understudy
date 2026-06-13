#' Plot a synthdid estimate
#'
#' Views of a fitted [sdid()], selected by `type`. The default is the
#' `"diagnostic"` panel (as for [stats::plot.lm()]); pass `type` for a single
#' focused view.
#' \describe{
#'   \item{`"diagnostic"` (default)}{a 2x2 panel of trajectory, effect, units,
#'     and weights, for a quick read on fit, validity, and influence.}
#'   \item{`"trajectory"`}{the observed treated average against the
#'     synthetic-control counterfactual over time, with the treatment onset
#'     marked and the time weights `lambda` drawn as a ribbon along the bottom.}
#'   \item{`"effect"`}{the per-period treatment effect (observed minus
#'     counterfactual) with a conformal band and a zero line: the pre-period
#'     should straddle zero, the post-period traces the dynamic effect.}
#'   \item{`"units"`}{a bubble plot of each control unit's own
#'     difference-in-differences contribution, sized by its weight, against the
#'     overall ATT (and its jackknife interval where defined). Shows whether the
#'     estimate rests on a few units; the full donor pool is drawn, negligible-
#'     weight units as small crosses. When axis labels are suppressed (the
#'     diagnostic panel), the most *influential* donors are labelled in place of
#'     every tick, with a leader line to each. Influence is the leave-one-out
#'     pull on the ATT, \eqn{\omega_i (d_i - \widehat{ATT}) / (1 - \omega_i)}
#'     (a Cook's-distance analogue): it is large only when a donor is both
#'     heavily weighted and far from the estimate, so it flags the units actually
#'     driving the result, not the heaviest-weighted nor the most extreme in
#'     isolation. A donor with an extreme effect but negligible weight is not
#'     flagged, since the estimator has already discounted it.}
#'   \item{`"weights"`}{the non-zero unit weights, largest first; the title
#'     reports "Top N" when more units carry weight than are shown.}
#' }
#'
#' All drawing uses base graphics, so results can be annotated with further base
#' calls. For a single, presentation-ready figure, read off [augment()] and draw
#' with ggplot2. Staggered-adoption fits are not supported here; use
#' [event_study()].
#'
#' @param x A `sdid`.
#' @param type One of `"diagnostic"`, `"trajectory"`, `"effect"`, `"units"`, or
#'   `"weights"`.
#' @param top For `type = "weights"`, the maximum number of units to show.
#' @param conf.level For `type = "effect"` (and the effect panel of the
#'   diagnostic), the conformal confidence level.
#' @param id.n For the unit bubble plot when axis labels are suppressed (as in
#'   the diagnostic panel), the number of most-influential donors to label,
#'   ranked by their leave-one-out influence on the ATT (a Cook's-distance
#'   analogue, \eqn{\omega_i (d_i - \widehat{ATT}) / (1 - \omega_i)}, combining
#'   weight and deviation from the estimate). Set `0` to suppress labels.
#' @param ... Passed to the underlying plot call.
#' @return `x`, invisibly.
#' @method plot sdid
#' @export
plot.sdid <- function(x, type = c("diagnostic", "trajectory", "effect",
                                  "units", "weights"),
                      top = 20, conf.level = 0.9, id.n = 3, ...) {
  abort_if_staggered(x, "plot")
  type <- rlang::arg_match(type)
  switch(type,
    diagnostic = plot_diagnostic(x, top = top, conf.level = conf.level,
                                 id.n = id.n, ...),
    trajectory = plot_trajectory(x, ...),
    effect = plot_effect(x, conf.level = conf.level, ...),
    units = plot_units(x, id.n = id.n, ...),
    weights = plot_weights(x, top = top, ...)
  )
  invisible(x)
}

# Modern qualitative accents: green for the observed/treated series and weights,
# orange for the synthetic counterfactual (Dark2), blue for the unit-contribution
# bubbles (a distinct series). Hardcoded to avoid a palette dependency.
sdid_green <- "#1B9E77"
sdid_orange <- "#D95F02"
sdid_blue <- "#4C72B0"

# Truncate long axis labels, marking truncation with a dot. Primary cap is the
# first `n` characters; a secondary cap by rendered width then shrinks the few
# labels that still overrun `n` average glyphs (proportional fonts make wide
# capitals and multi-word names render wider than the character count implies,
# so they would spill the margin otherwise).
abbrev_labels <- function(s, n = 10, cex = 0.7) {
  out <- ifelse(nchar(s) > n, paste0(substr(s, 1, n), "."), s)
  if (grDevices::dev.cur() == 1L) {
    return(out)
  }
  budget <- graphics::strwidth(strrep("0", n), cex = cex, units = "inches")
  shrink <- function(lab) {
    while (nchar(lab) > 2L &&
           graphics::strwidth(lab, cex = cex, units = "inches") > budget) {
      core <- sub("\\.$", "", lab)
      lab <- paste0(substr(core, 1, nchar(core) - 1L), ".")
    }
    lab
  }
  vapply(out, shrink, character(1), USE.NAMES = FALSE)
}

estimator_label <- function(x) {
  switch(attr(x, "estimator"),
    sdid = "Synthetic diff-in-diff",
    sc = "Synthetic control",
    did = "Difference-in-differences",
    "synthdid"
  )
}

# Onset x position (between the last pre and first post period), or NA.
onset_x <- function(time, T0) {
  if (is.numeric(time) && T0 >= 1L && T0 < length(time)) {
    mean(time[c(T0, T0 + 1L)])
  } else {
    NA_real_
  }
}

# Covariate-adjusted outcome matrix (Y - X beta).
adjusted_Y <- function(x) {
  setup <- attr(x, "setup")
  w <- attr(x, "weights")
  Y <- setup$Y
  if (dim(setup$X)[3] > 0) {
    for (k in seq_len(dim(setup$X)[3])) Y <- Y - w$beta[k] * setup$X[, , k]
  }
  Y
}

# Treated vs synthetic-control trajectories, onset marker, lambda ribbon.
plot_trajectory <- function(x, lambda.ribbon = TRUE, ...) {
  p <- sdid_paths(x)
  T0 <- attr(x, "setup")$T0
  xt <- if (is.numeric(p$time)) p$time else seq_along(p$time)
  graphics::matplot(
    xt, cbind(p$treated, p$synthetic), type = "l", lty = c(1, 2),
    col = c(sdid_green, sdid_orange), lwd = 2, xlab = "", ylab = "outcome",
    main = sprintf("%s: att = %.4g", estimator_label(x), as.numeric(x)), ...
  )
  graphics::legend("topright", c("Treated", "Synthetic control"),
                   lty = c(1, 2), col = c(sdid_green, sdid_orange), lwd = 2,
                   bty = "n", cex = 0.8)
  ox <- onset_x(xt, T0)
  if (!is.na(ox)) graphics::abline(v = ox, lty = 3, col = "grey50")
  if (lambda.ribbon) {
    lam <- attr(x, "weights")$lambda
    if (length(lam) && any(lam > 0)) {
      usr <- graphics::par("usr")
      base <- usr[3]
      h <- 0.1 * (usr[4] - usr[3])
      xs <- xt[seq_len(T0)]
      wbar <- if (length(xs) > 1) min(diff(sort(xs))) * 0.7 else 0.7
      graphics::rect(xs - wbar / 2, base, xs + wbar / 2, base + h * (lam / max(lam)),
                     col = grDevices::adjustcolor(sdid_green, 0.35), border = NA)
      # Annotate the ribbon so the bars are self-explaining (plotmath lambda
      # avoids a non-ASCII literal in the source).
      graphics::text(xs[1], base + h * 1.25, labels = expression(lambda ~ "(time weights)"),
                     pos = 4, offset = 0, cex = 0.6, col = sdid_green)
    }
  }
  invisible(x)
}

# Per-period effect with a conformal band and a zero line.
plot_effect <- function(x, conf.level = 0.9, ...) {
  a <- suppressWarnings(augment(x, conf.int = TRUE, conf.level = conf.level,
                                target = "effect"))
  T0 <- attr(x, "setup")$T0
  xt <- if (is.numeric(a$time)) a$time else seq_along(a$time)
  ord <- order(xt)
  graphics::plot(
    xt, a$.resid, type = "n",
    ylim = range(a$.conf.low, a$.conf.high, 0), xlab = "", ylab = "effect",
    main = sprintf("Per-period effect (%g%% conformal)", 100 * conf.level), ...
  )
  # Conformal band as a shaded ribbon (the band is contiguous over time).
  graphics::polygon(
    c(xt[ord], rev(xt[ord])), c(a$.conf.low[ord], rev(a$.conf.high[ord])),
    col = grDevices::adjustcolor(sdid_green, 0.18), border = NA
  )
  # Fine dotted lines tracing the band's outer bounds.
  graphics::lines(xt[ord], a$.conf.low[ord], lty = 3, lwd = 1, col = sdid_green)
  graphics::lines(xt[ord], a$.conf.high[ord], lty = 3, lwd = 1, col = sdid_green)
  # Zero effect lies on the synthetic counterfactual, so colour it orange to match.
  graphics::abline(h = 0, lty = 2, col = sdid_orange)
  ox <- onset_x(xt, T0)
  if (!is.na(ox)) graphics::abline(v = ox, lty = 3, col = "grey50")
  graphics::lines(xt[ord], a$.resid[ord], col = sdid_green, lwd = 2)
  graphics::points(xt, a$.resid, pch = 19, cex = 0.7, col = sdid_green)
  invisible(x)
}

# Bubble plot: each control's own DiD contribution, sized by its weight, against
# the ATT (and its jackknife band where defined).
plot_units <- function(x, labels = TRUE, id.n = 3, negligible = 1e-3, ...) {
  setup <- attr(x, "setup")
  w <- attr(x, "weights")
  Y <- adjusted_Y(x)
  N0 <- setup$N0
  T0 <- setup$T0
  n <- nrow(Y)
  t <- ncol(Y)
  N1 <- n - N0
  T1 <- t - T0
  lambda.pre <- c(w$lambda, rep(0, T1))
  lambda.post <- c(rep(0, T0), rep(1 / T1, T1))
  omega.treat <- c(rep(0, N0), rep(1 / N1, N1))
  treated_term <- as.numeric(omega.treat %*% Y %*% (lambda.post - lambda.pre))
  control_term <- as.numeric(Y[seq_len(N0), , drop = FALSE] %*% (lambda.post - lambda.pre))
  difs <- treated_term - control_term
  om <- w$omega
  lab <- rownames(Y)[seq_len(N0)]
  if (is.null(lab)) lab <- as.character(seq_len(N0))

  ord <- order(om, decreasing = TRUE)
  difs <- difs[ord]; om <- om[ord]; lab <- lab[ord]
  big <- om > negligible
  cexs <- 0.6 + 3 * sqrt(om / max(om))
  att <- as.numeric(x)

  se <- suppressWarnings(tryCatch(sqrt(vcov(x, method = "jackknife")[1, 1]),
                                  error = function(e) NA_real_))
  # Pad the y-range 10% each end so bubbles and their labels are not clipped;
  # include the jackknife band so it stays in view.
  yr <- range(difs, na.rm = TRUE)
  if (is.finite(se)) yr <- range(yr, att + c(-1.96, 1.96) * se)
  pad <- 0.1 * diff(yr)

  graphics::plot(
    seq_len(N0), difs, type = "n", xaxt = "n", xlab = "",
    ylab = "per-unit effect", ylim = yr + c(-pad, pad),
    main = "Unit contributions (size = weight)", ...
  )
  if (is.finite(se)) {
    graphics::abline(h = att + c(-1.96, 1.96) * se, lty = 2, col = "grey60")
  }
  # Neutral dotted ATT reference: the bubbles are a distinct series, not the
  # treated/counterfactual pair, so this does not borrow the orange.
  graphics::abline(h = att, lty = 3, lwd = 1.5, col = "black")

  # Compact labelling (the diagnostic panel): flag only the most influential
  # donors instead of every axis tick. Influence is the leave-one-out pull on
  # the ATT, omega_i (dif_i - att) / (1 - omega_i): a Cook's-distance analogue
  # that is large only when a donor is both heavily weighted and far from the
  # ATT. Placement and leader lines are computed here so the leaders can be
  # drawn under the bubbles.
  sel <- integer(0)
  if (!labels && id.n > 0) {
    infl <- om * (difs - att) / pmax(1 - om, 1e-8)
    cand <- which(big)
    k <- min(id.n, length(cand))
    if (k > 0) {
      sel <- cand[order(abs(infl[cand]), decreasing = TRUE)[seq_len(k)]]
      # Push edge labels inward (right of left-edge points, left of right-edge
      # points) so long names are not clipped; otherwise place above/below the
      # ATT line to clear the central cloud.
      pos <- ifelse(sel <= 0.12 * N0, 4,
              ifelse(sel >= 0.88 * N0, 2,
              ifelse(difs[sel] >= att, 3, 1)))
      # text() offset is in character units; scale it to the bubble radius (cex)
      # plus a small gap, per label.
      lab_cex <- 0.65
      off <- 0.33 * cexs[sel] + 0.14
      cxy <- graphics::par("cxy")
      # Leader endpoint stops just short of the label. The name's near edge sits
      # at off * lab_cex character widths from the point (offset is in units of
      # the label's own cex), so end the line a small gap inside that so it does
      # not cut into the text.
      d <- pmax(off * lab_cex - 0.2, 0)
      lx <- sel + ifelse(pos == 4, d * cxy[1], ifelse(pos == 2, -d * cxy[1], 0))
      ly <- difs[sel] + ifelse(pos == 3, d * cxy[2], ifelse(pos == 1, -d * cxy[2], 0))
      # Leader from each point to its label, drawn before the bubbles so the
      # marker masks the inner segment; the visible connector runs from the
      # bubble edge to the name and disambiguates clustered bubbles.
      graphics::segments(sel, difs[sel], lx, ly, col = "grey55", lwd = 0.6)
    }
  }

  graphics::points(which(big), difs[big], cex = cexs[big], pch = 21,
                   bg = grDevices::adjustcolor(sdid_blue, 0.6), col = sdid_blue)
  graphics::points(which(!big), difs[!big], cex = 0.6, pch = 4,
                   col = grDevices::adjustcolor("grey", 0.5))

  if (labels) {
    # gap.axis = -1 forces every label; base R otherwise thins long names that
    # would overlap.
    graphics::axis(1, at = seq_len(N0), labels = lab, las = 2, cex.axis = 0.55,
                   gap.axis = -1)
  } else if (length(sel) > 0) {
    for (j in seq_along(sel)) {
      i <- sel[j]
      graphics::text(i, difs[i], labels = lab[i], pos = pos[j],
                     offset = off[j], cex = lab_cex, col = "black")
    }
  }
  invisible(x)
}

# Bar chart of the largest unit weights.
plot_weights <- function(x, top = 20, ...) {
  setup <- attr(x, "setup")
  omega <- attr(x, "weights")$omega
  labels <- rownames(setup$Y)[seq_len(setup$N0)]
  if (is.null(labels)) labels <- as.character(seq_len(setup$N0))
  n_pos <- sum(omega > 1e-10)
  keep <- order(omega, decreasing = TRUE)[seq_len(min(top, n_pos))]
  # Signal that this is a ranked top-N view (the bubble plot shows the full
  # donor pool, so bar count < bubble count is expected when truncated).
  main <- if (length(keep) < n_pos) {
    sprintf("Top %d unit weights (omega)", length(keep))
  } else {
    "Unit weights (omega)"
  }
  # Standalone (not inside the diagnostic panel grid): widen the left margin so
  # the horizontal unit labels have room. The diagnostic sets its own margins.
  if (all(graphics::par("mfrow") == 1L)) {
    op <- graphics::par(mar = c(5, 6.5, 4, 2) + 0.1)
    on.exit(graphics::par(op), add = TRUE)
  }
  graphics::barplot(
    rev(omega[keep]), names.arg = rev(abbrev_labels(labels[keep])), horiz = TRUE, las = 1,
    cex.names = 0.7, xlab = "weight", main = main,
    col = grDevices::adjustcolor(sdid_blue, 0.7), border = sdid_blue, ...
  )
  invisible(x)
}

# 2x2 diagnostic panel.
plot_diagnostic <- function(x, top = 20, conf.level = 0.9, id.n = 3, ...) {
  op <- graphics::par(mfrow = c(2, 2), mar = c(4.5, 4, 2.5, 1))
  on.exit(graphics::par(op), add = TRUE)
  plot_trajectory(x, lambda.ribbon = TRUE)
  plot_effect(x, conf.level = conf.level)
  plot_units(x, labels = FALSE, id.n = id.n)
  plot_weights(x, top = min(top, 12))
  invisible(x)
}
