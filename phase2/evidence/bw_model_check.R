# Control for the misspecification finding: generate ranked set samples FROM the constant-alpha
# (Bohn-Wolfe) model itself and check that the known-f, known-alpha RSS likelihood estimator is
# then unbiased and gains roughly what the asymptotic calculation predicts. If so, the bias seen
# under concomitant (Dell-Clutter) ranking is model misspecification, not a coding error.
# Run from the phase2/evidence/ folder:  Rscript --vanilla bw_model_check.R [reps]
args <- commandArgs(trailingOnly = TRUE); reps <- if (length(args)) as.integer(args[1]) else 1000L
proj <- normalizePath(file.path("..", ".."))
for (f in list.files(file.path(proj, "semirss", "R"), full.names = TRUE)) source(f)

# judged rank r: draw the true rank h from alpha[r, ], then take the h-th order statistic of a fresh set
rmix_rss_bw <- function(n, H, pi, mu, err, A) {
  r <- rep(seq_len(H), times = n); N <- length(r)
  h <- vapply(r, function(k) sample.int(H, 1, prob = A[k, ]), 1L)
  z <- matrix(sample.int(length(pi), N * H, TRUE, pi), N, H)
  xs <- t(apply(matrix(mu[z] + err$r(N * H), N, H), 1, sort))
  data.frame(x = xs[cbind(seq_len(N), h)], rank = r)
}

set.seed(20261118)
pi <- c(0.4, 0.6); mu <- c(0, 3); s <- 0.5; e <- error_dist("normal", s); H <- 5; n <- 18
A <- true_alpha(H, pi, mu, e, 0.9, nsets = 2e5)              # same alpha as the rho = 0.9 scenarios
Uh <- matrix(1 / H, H, H)
est <- array(NA_real_, c(reps, 3, 3), dimnames = list(NULL, c("par_ignore", "par_oracle", "par_identity"), c("pi1", "mu1", "mu2")))
for (i in seq_len(reps)) {
  d <- rmix_rss_bw(n, H, pi, mu, e, A)
  for (m in 1:3) {
    a0 <- list(Uh, A, diag(H))[[m]]
    f <- fit_semimix(d$x, d$rank, H, pi_update = "rank", alpha = "fixed", alpha0 = a0, f_known = e, ml_step = TRUE,
                     control = fit_control(tol = 1e-8))
    est[i, m, ] <- c(f$pi[1], f$mu)
  }
}
truth <- c(0.4, 0, 3)
cat(sprintf("Data generated from the constant-alpha model, H = %d, n = %d, alpha from Dell-Clutter rho = 0.9 (alpha11 = %.3f), %d replicates\n\n",
            H, n, A[1, 1], reps))
cat("method         bias pi1  bias mu1  bias mu2 | MSE ratio vs par_ignore: pi1, mu1, mu2\n")
for (m in dimnames(est)[[2]]) {
  b <- colMeans(est[, m, ]) - truth; se <- apply(est[, m, ], 2, sd) / sqrt(reps)
  r <- vapply(1:3, function(k) paired_mse_ratio(est[, m, k], est[, "par_ignore", k], truth[k]), numeric(3))
  cat(sprintf("%-12s %8.4f  %8.4f  %8.4f | %.3f (%.3f)  %.3f (%.3f)  %.3f (%.3f)\n", m, b[1], b[2], b[3],
              r[2, 1], r[3, 1], r[2, 2], r[3, 2], r[2, 3], r[3, 3]))
  cat(sprintf("%-12s   (se %.4f, %.4f, %.4f)\n", "", se[1], se[2], se[3]))
}
av <- asymptotic_variances(0.4, mu, s, H, A)
cat(sprintf("\nAsymptotic variance ratio rank / ignore under this model: pi %.3f, mu1 %.3f, mu2 %.3f\n",
            av["rank", 1] / av["ignore", 1], av["rank", 2] / av["ignore", 2], av["rank", 3] / av["ignore", 3]))
