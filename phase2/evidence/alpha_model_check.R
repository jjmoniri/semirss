# Is the constant-alpha misplacement model  f_[r](x) = sum_h alpha_rh g_(h:H)(x)  (thesis eq. 3.5,
# Hatefi et al.) true when ranking follows the Dell-Clutter concomitant model used in the
# simulations?  Compare, by Monte Carlo, the actual distribution of the unit judged rank r with
# the alpha-mixture of order-statistic distributions, alpha taken from the same simulated sets.
# Run from the phase2/evidence/ folder:  Rscript --vanilla alpha_model_check.R
proj <- normalizePath(file.path("..", ".."))
for (f in list.files(file.path(proj, "semirss", "R"), full.names = TRUE)) source(f)
set.seed(20261118)
pi <- c(0.4, 0.6); mu <- c(0, 3); s <- 0.5; e <- error_dist("normal", s); nsets <- 4e5
for (H in c(3, 5)) for (rho in c(0.9, 0.5)) {
  tau <- dell_clutter_tau(rho, pi, mu, s)
  z <- matrix(sample.int(2, nsets * H, TRUE, pi), nsets, H); x <- matrix(mu[z] + e$r(nsets * H), nsets, H)
  u <- x + tau * rnorm(nsets * H)
  jr <- row_ranks(u); tr <- row_ranks(x)
  xs <- t(apply(x, 1, sort))                                     # order statistics of each set
  A <- unclass(table(factor(jr, 1:H), factor(tr, 1:H))) / nsets  # empirical alpha (not symmetrised)
  cat(sprintf("\nH = %d, rho = %.1f (alpha11 = %.3f)\n", H, rho, A[1, 1]))
  cat("  r | E[X_[r]] actual | alpha-model | diff (se) | P(X_[r] < 1.5): actual, model | KS distance\n")
  for (r in 1:H) {
    xr <- x[jr == r]                                             # judged-rank-r units (one per set)
    w <- A[r, ]; m_model <- sum(w * colMeans(xs))
    p_model <- sum(w * colMeans(xs < 1.5))
    grid <- seq(-1.5, 4.5, by = 0.01)
    F_act <- ecdf(xr)(grid)
    F_mod <- rowSums(sapply(1:H, function(h) w[h] * ecdf(xs[, h])(grid)))
    cat(sprintf("  %d | %8.4f | %8.4f | %7.4f (%.4f) | %.4f, %.4f | %.4f\n", r, mean(xr), m_model,
                mean(xr) - m_model, sd(xr) / sqrt(length(xr)), mean(xr < 1.5), p_model, max(abs(F_act - F_mod))))
  }
}
cat("\nUnder perfect ranking the two coincide by construction. Differences far beyond the Monte Carlo\n")
cat("error mean the constant-alpha model is misspecified for concomitant (Dell-Clutter) ranking.\n")
