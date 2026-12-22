# Publication figures for the manuscript and supplement, built from the full-study summary.
# Run from the paper/ folder:  Rscript --vanilla make_figures.R
# Reads ../semirss/results/full/full_summary.csv; writes figures/*.pdf (cairo, fonts embedded) and
# matching PNG previews. No titles are drawn inside the figures: captions are in the LaTeX source.
# Every plotted value is a cell-level paired MSE ratio from the summary file; nothing is clipped
# (each row of panels uses a log scale fitted to its own data).
csv <- file.path("..", "semirss", "results", "full", "full_summary.csv")
d <- utils::read.csv(csv, stringsAsFactors = FALSE)
dir.create("figures", showWarnings = FALSE)
rk_lev <- c("perfect1", "dc0.95", "dc0.9", "dc0.7", "dc0.5", "bw0.9", "bw0.7")
d$rk <- factor(paste0(d$ranking, d$rho), rk_lev)
m <- d[d$part == "main", ]
ink <- "#1a1a1a"; ink2 <- "#555555"; grid_col <- "#e6e6e6"
pal <- c(thesis_est = "#2a78d6", thesis_id = "#eb6834", ml_uniform = "#8a6d00", srs = "#1baf7a", rss_ignore = "#555555")
pch <- c(thesis_est = 16, thesis_id = 17, ml_uniform = 15, srs = 18, rss_ignore = 1)
lty <- c(thesis_est = 1, thesis_id = 2, ml_uniform = 4, srs = 3, rss_ignore = 1)
lab <- c(thesis_est = expression(CDA(hat(alpha))), thesis_id = "CDA(I)", ml_uniform = "RI-L", srs = "SRS", rss_ignore = "RI-WM")
both <- function(stem, w, h, fn) {
  grDevices::cairo_pdf(file.path("figures", paste0(stem, ".pdf")), width = w, height = h, family = "sans", pointsize = 10.5); fn(); invisible(grDevices::dev.off())
  grDevices::png(file.path("figures", paste0(stem, ".png")), width = w, height = h, units = "in", res = 200, pointsize = 10.5, type = "cairo"); fn(); invisible(grDevices::dev.off())
}
base_par <- function() graphics::par(family = "sans", col.axis = ink2, col.lab = ink, fg = ink2, las = 1, mgp = c(2, 0.5, 0), tcl = -0.25, cex.axis = 0.95)
log_ticks <- function(yl) { cand <- if (yl[2] / yl[1] > 3) c(0.2, 0.3, 0.5, 0.7, 1, 1.5, 2, 3, 4, 6, 8) else
                              c(0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.1, 1.25, 1.5, 2, 2.5, 3, 4, 5, 6, 8)
  t <- cand[cand >= yl[1] & cand <= yl[2]]; if (length(t) > 8) t <- t[c(TRUE, FALSE)]; unique(c(t, 1)) }
xpos <- function(r) c(perfect1 = 1, dc0.95 = 0.95, dc0.9 = 0.9, dc0.7 = 0.7, dc0.5 = 0.5, bw0.9 = 0.9, bw0.7 = 0.7)[as.character(r)]
xoff <- function(r) ifelse(grepl("^bw", as.character(r)), 0.025, 0)

## ---------------------------------------------------------------- ratio against rho, by separation
# rows: parameters; columns: separations; points: cells (N <= 150); line: median over cells of the
# concomitant / perfect levels; constant-weight (CW) cells drawn hollow just right of their matched rho
fig_ratio <- function(law, meths) function() {
  base_par(); graphics::par(mfrow = c(3, 3), mar = c(2.6, 3.2, 1.5, 0.4), oma = c(3.2, 0, 0.6, 0))
  x0 <- m[m$err == law & m$N <= 150 & m$method %in% meths, ]
  pars <- c(pi1 = "pi[1]", mu1 = "mu[1]", mu2 = "mu[2]")
  for (p in names(pars)) {
    col <- paste0(p, "_ratio_vs_ignore_bothok")
    yl <- range(x0[[col]], na.rm = TRUE); yl <- c(min(yl[1], 0.85) / 1.04, max(yl[2], 1.15) * 1.04)
    for (s in c(6, 4, 3)) {
      x <- x0[x0$sep == s & is.finite(x0[[col]]), ]
      graphics::plot(NA, xlim = c(1.05, 0.45), ylim = yl, log = "y", axes = FALSE, xlab = "", ylab = if (s == 6) "MSE ratio to RI-WM" else "")
      graphics::abline(h = log_ticks(yl), col = grid_col, lwd = 0.7); graphics::abline(h = 1, col = ink2, lwd = 1)
      graphics::axis(1, at = c(1, 0.9, 0.7, 0.5), labels = c("1", ".9", ".7", ".5"), lwd = 0, lwd.ticks = 0.6); graphics::axis(1, at = 0.95, labels = FALSE, lwd = 0, lwd.ticks = 0.6, tcl = -0.15)
      graphics::axis(2, at = log_ticks(yl), labels = formatC(log_ticks(yl), format = "fg", drop0trailing = TRUE), lwd = 0, lwd.ticks = 0.6)
      graphics::mtext(parse(text = sprintf("%s*','~~delta==%g*sigma", pars[p], s)), 3, 0.2, cex = 0.9, col = ink)
      if (p == "mu2") graphics::mtext(expression("ranking quality " * rho), 1, 1.7, cex = 0.85, col = ink)
      k <- 0
      for (me in meths) {
        y <- x[x$method == me, ]; if (!nrow(y)) next
        k <- k + 1; dx <- (k - (length(meths) + 1) / 2) * 0.008
        cw <- grepl("^bw", as.character(y$rk))
        graphics::points(xpos(y$rk) + xoff(y$rk) + dx, y[[col]], col = grDevices::adjustcolor(pal[me], 0.55),
                         pch = ifelse(cw, pch[me] - 15, pch[me]), cex = 0.55)
        z <- y[!cw, ]
        if (nrow(z)) { md <- tapply(z[[col]], xpos(z$rk), stats::median); xs <- as.numeric(names(md))
          graphics::lines(xs, md, col = pal[me], lty = lty[me], lwd = 1.6) }
      }
    }
  }
  graphics::par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  graphics::plot(0, 0, type = "n", axes = FALSE, xlab = "", ylab = "")
  graphics::legend("bottom", legend = c(lab[meths], "constant-weight (CW) cells"), col = c(pal[meths], ink2),
                   pch = c(pch[meths], 1), lty = c(lty[meths], NA), lwd = 1.6, ncol = length(meths) + 1, bty = "n", cex = 0.95, text.col = ink)
}
both("fig-ratio-normal", 6.5, 6.6, fig_ratio("normal", c("thesis_est", "thesis_id", "ml_uniform")))
both("fig-ratio-laplace", 6.5, 6.6, fig_ratio("laplace", c("thesis_est", "thesis_id", "ml_uniform")))
both("fig-ratio-t5", 6.5, 6.6, fig_ratio("t5", c("thesis_est", "thesis_id", "ml_uniform")))

## ---------------------------------------------------------------- failure rates (normal, with N = 300)
fig_fail <- function() {
  x <- m[m$err == "normal", ]; sz <- unique(x[order(x$N, x$H), c("H", "n", "N")])
  base_par(); graphics::par(mfrow = c(1, nrow(sz)), mar = c(3, 3.2, 1.4, 0.4), oma = c(2.6, 0, 0, 0))
  meths <- c("rss_ignore", "srs", "thesis_est", "thesis_id")
  ymax <- max(stats::aggregate(failed ~ method + N + H + sep + pi1_true, x[x$method %in% meths, ], mean)$failed) / 10 * 1.08
  for (i in seq_len(nrow(sz))) {
    graphics::plot(NA, xlim = c(6.3, 2.7), ylim = c(0, ymax), axes = FALSE, xlab = "", ylab = if (i == 1) "failed fits (%)" else "")
    graphics::abline(h = pretty(c(0, ymax)), col = grid_col, lwd = 0.7)
    graphics::axis(1, at = c(6, 4, 3), lwd = 0, lwd.ticks = 0.6); graphics::axis(2, lwd = 0, lwd.ticks = 0.6)
    graphics::mtext(sprintf("H = %d, n = %d (N = %d)", sz$H[i], sz$n[i], sz$N[i]), 3, 0.2, cex = 0.9, col = ink)
    graphics::mtext(expression("separation " * delta / sigma), 1, 1.7, cex = 0.85, col = ink)
    for (me in meths) for (pp in c(0.4, 0.2)) {
      y <- x[x$H == sz$H[i] & x$n == sz$n[i] & x$method == me & x$pi1_true == pp, ]
      a <- tapply(y$failed / 10, y$sep, mean); xs <- as.numeric(names(a))
      graphics::lines(xs, a, col = pal[me], lty = if (pp == 0.4) 1 else 2, lwd = 1.5); graphics::points(xs, a, col = pal[me], pch = pch[me], cex = 0.8)
    }
  }
  graphics::par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  graphics::plot(0, 0, type = "n", axes = FALSE, xlab = "", ylab = "")
  graphics::legend("bottom", legend = c("RI-WM (RSS)", "RI-WM (SRS)", lab["thesis_est"], "CDA(I)", expression(pi[1] == 0.4), expression(pi[1] == 0.2)),
                   col = c(pal[meths], ink2, ink2), pch = c(pch[meths], NA, NA), lty = c(1, 1, 1, 1, 1, 2), lwd = 1.5, ncol = 6, bty = "n", cex = 0.95, text.col = ink)
}
both("fig-failures-normal", 6.5, 2.7, fig_fail)

## ---------------------------------------------------------------- trend in N, with Monte Carlo uncertainty
# normal components, H = 5, 6 sigma; one point per cell (pi1 = 0.4 and 0.2, slightly offset) with
# +/- 2 Monte Carlo SE of the paired ratio; lines join the medians over the two cells
fig_trend <- function() {
  h5 <- m[m$err == "normal" & m$H == 5 & m$sep == 6, ]
  rks <- c("perfect1", "dc0.9", "dc0.7", "dc0.5", "bw0.9")
  cols <- c("#2a78d6", "#eb6834", "#1baf7a", "#8a6d00", "#6250d6"); pchs <- c(16, 17, 15, 18, 1)
  labs <- c("perfect", "C 0.9", "C 0.7", "C 0.5", "CW 0.9")
  base_par(); graphics::par(mfrow = c(1, 2), mar = c(3.2, 3.4, 1.6, 0.5), oma = c(2.4, 0, 0, 0))
  panels <- list(list("par_oracle", "mu2_ratio_vs_parignore", "mu2_ratio_se_vs_parignore", expression("P-RA vs P-RI: " * hat(mu)[2])),
                 list("thesis_id", "pi1_ratio_vs_ignore_bothok", "pi1_ratio_se_vs_ignore_bothok", expression("CDA(I) vs RI-WM: " * hat(pi)[1])))
  for (pn in panels) {
    y <- h5[h5$method == pn[[1]] & h5$rk %in% rks, ]
    lo <- y[[pn[[2]]]] - 2 * y[[pn[[3]]]]; hi <- y[[pn[[2]]]] + 2 * y[[pn[[3]]]]
    yl <- c(min(lo, 0.8) / 1.03, max(hi, 1.2) * 1.03)
    graphics::plot(NA, xlim = c(80, 340), ylim = yl, log = "xy", axes = FALSE, xlab = "", ylab = "MSE ratio")
    graphics::abline(h = log_ticks(yl), col = grid_col, lwd = 0.7); graphics::abline(h = 1, col = ink2)
    graphics::axis(1, at = c(90, 150, 300), lwd = 0, lwd.ticks = 0.6); graphics::axis(2, at = log_ticks(yl), labels = formatC(log_ticks(yl), format = "fg", drop0trailing = TRUE), lwd = 0, lwd.ticks = 0.6)
    graphics::mtext(pn[[4]], 3, 0.3, cex = 0.85, col = ink); graphics::mtext("sample size N", 1, 1.8, cex = 0.85, col = ink)
    for (j in seq_along(rks)) {
      z <- y[y$rk == rks[j], ]; off <- ifelse(z$pi1_true == 0.4, 0.97, 1.03) * (1 + (j - 3) * 0.012)
      graphics::segments(z$N * off, lo[y$rk == rks[j]], z$N * off, hi[y$rk == rks[j]], col = cols[j], lwd = 0.8)
      graphics::points(z$N * off, z[[pn[[2]]]], col = cols[j], pch = pchs[j], cex = 0.8)
      md <- tapply(z[[pn[[2]]]], z$N, stats::median); graphics::lines(as.numeric(names(md)), md, col = cols[j], lwd = 1.4)
    }
  }
  graphics::par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  graphics::plot(0, 0, type = "n", axes = FALSE, xlab = "", ylab = "")
  graphics::legend("bottom", legend = labs, col = cols, pch = pchs, lwd = 1.4, ncol = 5, bty = "n", cex = 0.95, text.col = ink)
}
both("fig-n-trend", 6.5, 3.0, fig_trend)
cat("figures written:", paste(list.files("figures", pattern = "pdf$"), collapse = ", "), "\n")
