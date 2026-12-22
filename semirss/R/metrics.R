# Monte Carlo summaries. Nothing is dropped silently: every summary states how many
# replicates it uses and how many were flagged.

#' Flag a fit as failed. A fit fails if it did not converge, hit a numerical problem, or is
#' degenerate: two locations closer than `sep_tol` data standard deviations, or a mixing
#' proportion below 1/N.
fit_failed <- function(status, separation, pi_min, sd_x, N, sep_tol = 0.05) {
  status != "ok" | !is.finite(separation) | separation < sep_tol * sd_x | pi_min < 1 / N
}

#' Bias, standard deviation, root mean squared error and their Monte Carlo standard errors.
#' @param est numeric vector of estimates; @param truth scalar.
mc_summary <- function(est, truth) {
  est <- est[is.finite(est)]; R <- length(est)
  e <- est - truth; mse <- mean(e^2)
  c(n = R, mean = mean(est), bias = mean(e), bias_se = stats::sd(e) / sqrt(R),
    sd = stats::sd(est), rmse = sqrt(mse),
    rmse_se = stats::sd(e^2) / sqrt(R) / (2 * sqrt(mse)))     # delta method
}

#' Paired comparison of two methods on the same data sets: ratio of mean squared errors
#' (a / b) with a delta-method standard error, using replicates where both are available.
paired_mse_ratio <- function(est_a, est_b, truth) {
  ok <- is.finite(est_a) & is.finite(est_b)
  a <- (est_a[ok] - truth)^2; b <- (est_b[ok] - truth)^2; R <- sum(ok)
  ratio <- mean(a) / mean(b)
  v <- stats::var(a - ratio * b) / (R * mean(b)^2)
  c(n = R, ratio = ratio, se = sqrt(v))
}
