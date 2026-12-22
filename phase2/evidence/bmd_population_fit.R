# Feasibility check for the illustration: what does the semi-parametric two-component
# location model find on the whole 3,228-row BMD file?  Diagnostic, not a result.
# Run from the phase2/evidence/ folder:  Rscript --vanilla bmd_population_fit.R [bandwidth rules]
# The bone-density data file read below is not distributed with this repository (see the
# top-level README.md); the saved output of this script is kept next to it.
# Each semi-parametric fit takes about 25 minutes at N = 3,228 (kernel cost grows as N^2).
args <- commandArgs(trailingOnly = TRUE); rules <- if (length(args)) args else c("centred", "pooled")
proj <- normalizePath(file.path("..", ".."))
for (f in list.files(file.path(proj, "semirss", "R"), full.names = TRUE)) source(f)
bd <- read.table(file.path(proj, "legacy/R_Codes/Real_Data_Analysis/RSS/H3_n30_RSS/bonedata1.txt"), sep = "\t", header = TRUE)
x <- bd$x
cat("N =", length(x), " mean", round(mean(x), 4), " sd", round(sd(x), 4), " skewness", round(mean((x - mean(x))^3) / sd(x)^3, 3), "\n")
cat("BMD is recorded to 2 decimals:", length(unique(x)), "distinct values\n\n")
cat("thesis 'population' values: pi1 0.8646, mu (0.6629, 0.8954), sigma 0.1169\n")
for (bw in rules) {
  t <- system.time(f <- fit_semimix(x, bandwidth = bw, control = fit_control(max_iter = 300, tol = 1e-5)))
  cat(sprintf("semi-parametric fit, bandwidth %-8s: status %s, %d iterations, pi1 %.4f, mu (%.4f, %.4f), bw %.4f  [%.0f s]\n",
              bw, f$status, f$iterations, f$pi[1], f$mu[1], f$mu[2], f$bw, t[3]))
}
# two-component homoscedastic normal mixture by EM, from the same starting values
i0 <- init_values(x); p <- i0$pi[1]; m <- i0$mu; s <- i0$sigma
for (it in 1:5000) {
  t1 <- p * dnorm(x, m[1], s); t2 <- (1 - p) * dnorm(x, m[2], s); w <- t1 / (t1 + t2)
  pn <- mean(w); mn <- c(sum(w * x) / sum(w), sum((1 - w) * x) / sum(1 - w))
  sn <- sqrt(mean(w * (x - mn[1])^2 + (1 - w) * (x - mn[2])^2))
  d <- max(abs(c(pn - p, mn - m, sn - s))); p <- pn; m <- mn; s <- sn
  if (d < 1e-10) break
}
ll2 <- sum(log(p * dnorm(x, m[1], s) + (1 - p) * dnorm(x, m[2], s)))
ll1 <- sum(dnorm(x, mean(x), sqrt(mean((x - mean(x))^2)), log = TRUE))
cat(sprintf("\nnormal mixture EM (equal variances): pi1 %.4f, mu (%.4f, %.4f), sigma %.4f, %d iterations\n", p, m[1], m[2], s, it))
cat(sprintf("BIC: one normal %.1f | two normals, equal variance %.1f  (smaller is better)\n",
            -2 * ll1 + 2 * log(length(x)), -2 * ll2 + 4 * log(length(x))))
cat(sprintf("separation / sigma = %.2f; the fitted two-normal density is %s\n", diff(m) / s,
            if (diff(m) / s < 2) "unimodal for any mixing proportion (separation below 2 sigma)" else "possibly bimodal"))
