# Information ceiling on a grid: what the ranks add beyond the design, and the design effect,
# for a two-component normal location mixture with known sigma and known alpha (Dell-Clutter
# ranking with correlation rho delivered as labelled). Asymptotic, by numerical integration.
# CAVEAT: for rho < 1 the stratum densities follow the constant-alpha (Bohn-Wolfe) model with alpha
# matched to Dell-Clutter ranking. That model is misspecified for concomitant ranking
# (alpha_model_check.R), so rows with rho < 1 do not describe concomitant ranking.
# Run from the phase2/evidence/ folder:  Rscript --vanilla information_grid.R
proj <- normalizePath(file.path("..", ".."))
for (f in list.files(file.path(proj, "semirss", "R"), full.names = TRUE)) source(f)
set.seed(20261118)
rows <- list()
for (H in c(3, 5)) for (sep in c(2, 3, 6)) for (rho in c(0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 1)) {
  s <- 0.5; mu <- c(0, sep * s); pi <- c(0.4, 0.6)
  A <- true_alpha(H, pi, mu, error_dist("normal", s), rho, nsets = 2e5)
  v <- asymptotic_variances(0.4, mu, s, H, A)
  rows[[length(rows) + 1]] <- data.frame(H = H, separation_sd = sep, rho = rho, alpha11 = A[1, 1],
    rank_vs_ignore_pi = v["rank", "pi1"] / v["ignore", "pi1"], rank_vs_ignore_mu1 = v["rank", "mu1"] / v["ignore", "mu1"],
    rank_vs_ignore_mu2 = v["rank", "mu2"] / v["ignore", "mu2"],
    ignore_vs_srs_pi = v["ignore", "pi1"] / v["srs", "pi1"], ignore_vs_srs_mu1 = v["ignore", "mu1"] / v["srs", "mu1"],
    ignore_vs_srs_mu2 = v["ignore", "mu2"] / v["srs", "mu2"])
}
d <- do.call(rbind, rows)
utils::write.csv(d, "information_grid.csv", row.names = FALSE)
cat("Asymptotic variance ratios (f and alpha known; pi1 = 0.4, sigma = 0.5). Below 1 favours the first method.\n")
cat("rank/ignore = what the ranks add beyond the design; ignore/srs = design effect.\n\n")
print(format(d, digits = 3), row.names = FALSE)
