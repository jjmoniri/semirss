# Figures and tables for the full study, built only from results/full/full_summary.csv (run
# full_summary.R first), so they regenerate as cells are added. Base graphics only.
# Run from the package root:  Rscript --vanilla inst/sim/full_figures.R [law] [outdir] [maxN]
#   law: normal (default), t5 or laplace; maxN: keep cells with N <= maxN (default all), e.g. 150
#   to compare laws on matched cells; file names then carry the suffix _N<maxN>max
# Writes to <outdir>/figures/:
#   fig1_ratio_vs_rho_<law>[_bothok].pdf/.png  MSE ratio against the rank-ignoring fit, by separation
#   fig2_failures_<law>.pdf/.png               failure rate against separation, by sample size
#   fig3_rank_information_<law>.pdf/.png       f-known fit with true alpha vs f-known rank-ignoring fit
#   tables_<law>.md                            the numbers behind the figures
args <- commandArgs(trailingOnly = TRUE)
law <- if (length(args) >= 1) args[1] else "normal"
outdir <- if (length(args) >= 2) args[2] else file.path("results", "full")
maxN <- if (length(args) >= 3) as.numeric(args[3]) else Inf    # e.g. 150 to compare laws on matched cells
figdir <- file.path(outdir, "figures"); dir.create(figdir, showWarnings = FALSE, recursive = TRUE)
d <- utils::read.csv(file.path(outdir, "full_summary.csv"), stringsAsFactors = FALSE)
d <- d[d$err == law & d$part == "main" & d$N <= maxN, ]
if (!nrow(d)) stop("no main cells for law ", law)
tag <- if (is.finite(maxN)) paste0(law, "_N", maxN, "max") else law     # file names
lawlab <- if (is.finite(maxN)) sprintf("%s, N <= %g", law, maxN) else law   # titles
d$size <- sprintf("H=%d, N=%d", d$H, d$N)
n_cells <- length(unique(d$id))

# categorical slots 1-5 of the reference palette, in fixed order; shapes and line types are a
# second encoding, so no series is identified by colour alone
pal <- c(thesis_est = "#2a78d6", thesis_id = "#eb6834", srs = "#1baf7a", ml_uniform = "#eda100", rss_ignore = "#52514e")
pch <- c(thesis_est = 16, thesis_id = 17, srs = 15, ml_uniform = 18, rss_ignore = 1)
lty <- c(thesis_est = 1, thesis_id = 2, srs = 3, ml_uniform = 4, rss_ignore = 1)
lab <- c(thesis_est = "Thesis algorithm, alpha estimated", thesis_id = "Thesis algorithm, alpha = identity",
         srs = "Rank-ignoring fit on an SRS", ml_uniform = "Rank-ignoring, likelihood-type update",
         rss_ignore = "Rank-ignoring fit (RSS)")
ink <- "#0b0b0b"; ink2 <- "#52514e"; grid_col <- "#e4e3df"
par_names <- c(pi1 = "pi[1]", mu1 = "mu[1]", mu2 = "mu[2]")
both <- function(stem, w, h, fn) {               # draw the same figure to PDF and PNG
  grDevices::pdf(file.path(figdir, paste0(stem, ".pdf")), width = w, height = h); fn(); invisible(grDevices::dev.off())
  grDevices::png(file.path(figdir, paste0(stem, ".png")), width = w, height = h, units = "in", res = 150); fn(); invisible(grDevices::dev.off())
}
setup <- function() graphics::par(family = "sans", col.axis = ink2, col.lab = ink, fg = ink2, las = 1, mgp = c(2.2, 0.6, 0), tcl = -0.3)

# ranking levels: concomitant ranking at its rho (perfect ranking drawn at rho = 1), and
# constant-alpha generation drawn as separate hollow markers just right of its matched rho
d$x <- d$rho + ifelse(d$ranking == "bw", 0.018, 0)
med_rng <- function(v) c(stats::median(v, na.rm = TRUE), range(v, na.rm = TRUE))
# range bars clipped to the panel's y-limits; a clipped end is drawn as an arrow head
bars <- function(xs, lo, hi, col, yl) {
  lo2 <- pmax(lo, yl[1]); hi2 <- pmin(hi, yl[2])
  graphics::segments(xs, lo2, xs, hi2, col = col, lwd = 1)
  up <- hi > yl[2]; dn <- lo < yl[1]
  if (any(up)) graphics::arrows(xs[up], hi2[up] / 1.06, xs[up], hi2[up], length = 0.05, col = col)
  if (any(dn)) graphics::arrows(xs[dn], lo2[dn] * 1.06, xs[dn], lo2[dn], length = 0.05, col = col)
}
YL1 <- c(0.6, 2)

## ---------------------------------------------------------------- figure 1
fig1 <- function(suffix) function() {
  setup(); graphics::par(mfrow = c(3, 3), mar = c(3.2, 3.4, 1.8, 0.6), oma = c(4.2, 0, 2.2, 0))
  meths <- intersect(c("thesis_est", "thesis_id", "srs", "ml_uniform"), unique(d$method))
  meths <- meths[vapply(meths, function(m) any(is.finite(d[[paste0("mu2_ratio_vs_ignore", suffix)]][d$method == m])), TRUE)]
  for (p in names(par_names)) for (s in c(6, 4, 3)) {
    col <- paste0(p, "_ratio_vs_ignore", suffix)
    x <- d[d$sep == s & d$method %in% meths & is.finite(d[[col]]), ]
    yl <- YL1
    graphics::plot(NA, xlim = c(1.04, 0.46), ylim = yl, log = "y", xlab = if (p == "mu2") "Ranking quality rho" else "",
                   ylab = if (s == 6) "MSE ratio" else "", axes = FALSE)
    graphics::abline(h = c(0.7, 0.8, 0.9, 1.1, 1.25, 1.5), col = grid_col, lwd = 0.8); graphics::abline(h = 1, col = ink2, lwd = 1.2)
    graphics::axis(1, at = c(1, 0.95, 0.9, 0.7, 0.5), labels = c("1", ".95", ".9", ".7", ".5"), lwd = 0, lwd.ticks = 0.8)
    graphics::axis(2, at = c(0.6, 0.7, 0.8, 0.9, 1, 1.25, 1.5, 2), lwd = 0, lwd.ticks = 0.8)
    graphics::mtext(bquote(.(parse(text = par_names[p])[[1]]) * ",  separation " * .(s) * sigma), 3, 0.3, cex = 0.8, col = ink)
    for (m in meths) {
      for (gen in c("dc", "bw")) {
        y <- x[x$method == m & (x$ranking == gen | (gen == "dc" & x$ranking == "perfect")), ]
        if (!nrow(y)) next
        st <- t(sapply(split(y[[col]], y$x), med_rng)); xs <- as.numeric(rownames(st))
        bars(xs, st[, 2], st[, 3], pal[m], yl)
        if (gen == "dc") graphics::lines(xs, st[, 1], col = pal[m], lty = lty[m], lwd = 2)
        graphics::points(xs, st[, 1], col = pal[m], pch = if (gen == "dc") pch[m] else pch[m] - 15 + 0, cex = 1.1,
                         bg = if (gen == "bw") "white" else NA)
      }
    }
  }
  graphics::par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  graphics::plot(0, 0, type = "n", axes = FALSE, xlab = "", ylab = "")
  graphics::legend("bottom", legend = c(lab[meths], "hollow: constant-alpha generation"), col = c(pal[meths], ink2),
                   pch = c(pch[meths], 1), lty = c(lty[meths], NA), lwd = 2, ncol = 3, bty = "n", cex = 0.85, text.col = ink)
  graphics::mtext(sprintf("MSE ratio against the rank-ignoring fit on the same RSS (%s; median, bars = range over cells, arrows = clipped)%s",
                          lawlab, if (suffix == "") "" else "; replicates where neither fit failed"),
                  3, -1.4, cex = 0.8, col = ink)
}
both(paste0("fig1_ratio_vs_rho_", tag), 9.5, 9, fig1(""))
both(paste0("fig1_ratio_vs_rho_", tag, "_bothok"), 9.5, 9, fig1("_bothok"))

## ---------------------------------------------------------------- figure 2
fig2 <- function() {
  sizes <- unique(d$size[order(d$N, d$H)])
  setup(); graphics::par(mfrow = c(1, length(sizes)), mar = c(3.4, 3.4, 1.8, 0.6), oma = c(3.2, 0, 1.8, 0))
  meths <- c("rss_ignore", "thesis_est", "thesis_id", "srs")
  ymax <- max(100 * stats::aggregate(failed ~ method + size + sep, d[d$method %in% meths, ], mean)$failed / 1000) * 1.08
  for (sz in sizes) {
    graphics::plot(NA, xlim = c(6.3, 2.7), ylim = c(0, ymax), xlab = "Separation (sigma)", ylab = if (sz == sizes[1]) "Failed fits (%)" else "", axes = FALSE)
    graphics::abline(h = pretty(c(0, ymax)), col = grid_col, lwd = 0.8)
    graphics::axis(1, at = c(6, 4, 3), lwd = 0, lwd.ticks = 0.8); graphics::axis(2, lwd = 0, lwd.ticks = 0.8)
    graphics::mtext(sz, 3, 0.3, cex = 0.8, col = ink)
    for (m in meths) for (pp in c(0.4, 0.2)) {
      y <- d[d$size == sz & d$method == m & d$pi1_true == pp, ]
      if (!nrow(y)) next
      a <- tapply(y$failed / 10, y$sep, mean); xs <- as.numeric(names(a))
      graphics::lines(xs, a, col = pal[m], lty = if (pp == 0.4) 1 else 2, lwd = 2)
      graphics::points(xs, a, col = pal[m], pch = pch[m], cex = 1)
    }
  }
  graphics::par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  graphics::plot(0, 0, type = "n", axes = FALSE, xlab = "", ylab = "")
  graphics::legend("bottom", legend = c(lab[meths], "solid: pi1 = 0.4", "dashed: pi1 = 0.2"), col = c(pal[meths], ink2, ink2),
                   pch = c(pch[meths], NA, NA), lty = c(rep(1, 4), 1, 2), lwd = 2, ncol = 3, bty = "n", cex = 0.85, text.col = ink)
  graphics::mtext(sprintf("Failed fits (collapse, degenerate proportion or iteration cap), %s components; mean over the 7 ranking levels", lawlab),
                  3, -1.3, cex = 0.8, col = ink)
}
both(paste0("fig2_failures_", tag), 10, 4.2, fig2)

## ---------------------------------------------------------------- figure 3
# par_oracle (f known, true alpha, full RSS likelihood) against par_ignore (f known, ranks
# ignored). Where the constant-alpha model holds (perfect ranking, constant-alpha generation) this
# is the most the ranks can add for a known f. Under concomitant ranking the same fit is
# misspecified, so those points are drawn hollow and are NOT a ceiling.
fig3 <- function() {
  setup(); graphics::par(mfrow = c(1, 3), mar = c(3.4, 3.4, 1.8, 0.6), oma = c(4.4, 0, 1.8, 0))
  x0 <- d[d$method == "par_oracle", ]
  sep_col <- c(`6` = "#2a78d6", `4` = "#eb6834", `3` = "#1baf7a"); sep_pch <- c(`6` = 16, `4` = 17, `3` = 15)
  for (p in names(par_names)) {
    col <- paste0(p, "_ratio_vs_parignore")
    graphics::plot(NA, xlim = c(1.04, 0.46), ylim = range(c(0.75, 1.15, x0[[col]]), na.rm = TRUE), log = "y",
                   xlab = "Ranking quality rho", ylab = if (p == "pi1") "MSE ratio" else "", axes = FALSE)
    graphics::abline(h = c(0.8, 0.9, 1.1), col = grid_col, lwd = 0.8); graphics::abline(h = 1, col = ink2, lwd = 1.2)
    graphics::axis(1, at = c(1, 0.95, 0.9, 0.7, 0.5), labels = c("1", ".95", ".9", ".7", ".5"), lwd = 0, lwd.ticks = 0.8)
    graphics::axis(2, at = c(0.7, 0.8, 0.9, 1, 1.1, 1.2), lwd = 0, lwd.ticks = 0.8)
    graphics::mtext(parse(text = par_names[p]), 3, 0.3, cex = 0.85, col = ink)
    for (s in c(6, 4, 3)) {
      held <- x0[x0$sep == s & x0$ranking %in% c("perfect", "bw"), ]
      st <- t(sapply(split(held[[col]], held$x), med_rng)); xs <- as.numeric(rownames(st))
      graphics::segments(xs, st[, 2], xs, st[, 3], col = sep_col[as.character(s)])
      graphics::lines(xs, st[, 1], col = sep_col[as.character(s)], lwd = 2)
      graphics::points(xs, st[, 1], col = sep_col[as.character(s)], pch = sep_pch[as.character(s)], cex = 1.1)
      mis <- x0[x0$sep == s & x0$ranking == "dc", ]
      st <- t(sapply(split(mis[[col]], mis$x), med_rng)); xs <- as.numeric(rownames(st))
      graphics::points(xs, st[, 1], col = sep_col[as.character(s)], pch = sep_pch[as.character(s)] - 15, cex = 1.1)
      graphics::lines(xs, st[, 1], col = sep_col[as.character(s)], lty = 3, lwd = 1)
    }
  }
  graphics::par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  graphics::plot(0, 0, type = "n", axes = FALSE, xlab = "", ylab = "")
  graphics::legend("bottom", inset = c(0, 0.06), legend = c("separation 6 sigma", "4 sigma", "3 sigma"),
                   col = sep_col, pch = sep_pch, lty = 1, lwd = 2, ncol = 3, bty = "n", cex = 0.85, text.col = ink)
  graphics::legend("bottom", legend = c("filled, solid: constant-alpha model holds (perfect ranking; constant-alpha generation)",
                                        "hollow, dotted: concomitant ranking (model misspecified)"),
                   col = ink2, pch = c(16, 1), lty = c(1, 3), lwd = c(2, 1), ncol = 2, bty = "n", cex = 0.85, text.col = ink)
  graphics::mtext(sprintf("Known f: full RSS likelihood with the true alpha vs ranks ignored (%s components; median, bars = range over cells)", lawlab),
                  3, -1.3, cex = 0.8, col = ink)
}
both(paste0("fig3_rank_information_", tag), 10, 4.4, fig3)

## ---------------------------------------------------------------- tables
rk_lev <- c("perfect1", "dc0.95", "dc0.9", "dc0.7", "dc0.5", "bw0.9", "bw0.7")
d$rk <- factor(paste0(d$ranking, d$rho), rk_lev)
fmt <- function(v) if (all(is.na(v))) "" else { q <- med_rng(v); sprintf("%.2f [%.2f, %.2f]", q[1], q[2], q[3]) }
md <- c(sprintf("# Full study tables: %s components", lawlab), "",
        sprintf("Generated by `inst/sim/full_figures.R` from `full_summary.csv` on %s; %d main cells present.", format(Sys.Date()), n_cells),
        "Entries are the median [min, max] over cells of the paired MSE ratio against the rank-ignoring fit on the same RSS (all replicates).",
        "SRS entries compare independent samples, so their per-cell SE is larger (typically 0.07-0.15, median 0.10).", "")
md <- c(md, "## Failed fits (% of replicates, mean over cells)", "",
        "| Method | Separation | Size | Failed % | of which: iteration cap | degenerate |", "|-|-|-|-|-|-|")
a <- stats::aggregate(cbind(failed, n_maxiter, n_degenerate, reps) ~ method + sep + size, d, sum)
a <- a[order(-a$sep, a$size, a$method), ]
md <- c(md, sprintf("| %s | %g | %s | %.2f | %d | %d |", a$method, a$sep, a$size, 100 * a$failed / a$reps, a$n_maxiter, a$n_degenerate), "")
for (p in names(par_names)) for (s in c(6, 4, 3)) {
  md <- c(md, sprintf("## %s, separation %g sigma", p, s), "", paste0("| Method | ", paste(rk_lev, collapse = " | "), " |"),
          paste0("|-", strrep("|-", length(rk_lev)), "|"))
  for (m in c("thesis_est", "thesis_id", "srs", "ml_uniform", "par_ignore", "par_oracle")) {
    x <- d[d$sep == s & d$method == m, ]
    if (!nrow(x)) next
    md <- c(md, paste0("| ", m, " | ", paste(sapply(rk_lev, function(r) fmt(x[[paste0(p, "_ratio_vs_ignore")]][x$rk == r])), collapse = " | "), " |"))
  }
  md <- c(md, "")
}
md <- c(md, "## f known: full likelihood with true alpha vs ranks ignored (par_oracle / par_ignore)", "",
        "Only the perfect and bw columns are a ceiling; under concomitant ranking (dc) the fit is misspecified.", "")
for (p in names(par_names)) {
  md <- c(md, sprintf("### %s", p), "", paste0("| Separation | ", paste(rk_lev, collapse = " | "), " |"), paste0("|-", strrep("|-", length(rk_lev)), "|"))
  for (s in c(6, 4, 3)) {
    x <- d[d$sep == s & d$method == "par_oracle", ]
    md <- c(md, paste0("| ", s, " | ", paste(sapply(rk_lev, function(r) fmt(x[[paste0(p, "_ratio_vs_parignore")]][x$rk == r])), collapse = " | "), " |"))
  }
  md <- c(md, "")
}
writeLines(md, file.path(figdir, paste0("tables_", tag, ".md")))
cat(sprintf("%s: %d main cells; figures and tables written to %s\n", tag, n_cells, figdir))
