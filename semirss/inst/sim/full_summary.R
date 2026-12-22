# Summary of the full simulation study, rebuilt from the saved cell files.
# One row per cell x method: failures split by cause; bias, SD, RMSE (with Monte Carlo SE) over
# every replicate that returned estimates (failed fits included; n_estimates says how many, and a
# fit that raised an error has none); RMSE over non-failed replicates; paired MSE ratios against
# rss_ignore (and, where present, against ml_uniform and par_ignore), over all replicates and,
# secondarily, over replicates where neither fit failed; alpha-hat accuracy.
# Run from the package root:  Rscript --vanilla inst/sim/full_summary.R [outdir]
args <- commandArgs(trailingOnly = TRUE)
outdir <- if (length(args) >= 1) args[1] else file.path("results", "full")
for (f in list.files("R", full.names = TRUE)) source(f)
files <- sort(list.files(outdir, pattern = "^cell_.*\\.rds$", full.names = TRUE))
if (!length(files)) stop("no cell files in ", outdir)
rows <- list()
for (fl in files) {
  o <- readRDS(fl); s <- o$scenario; arr <- o$estimates; A <- o$true_alpha
  N <- s$H * s$n; truth <- c(pi1 = s$pi1, mu1 = 0, mu2 = s$mu2); meth <- dimnames(arr)[[1]]
  base <- function(m) if (m %in% meth) t(arr[m, , ]) else NULL
  b_ig <- base("rss_ignore"); b_mu <- base("ml_uniform"); b_pi <- base("par_ignore")
  is_failed <- function(q) is.na(q[, "ok"]) | fit_failed(ifelse(q[, "ok"] %in% 1, "ok", "x"), q[, "sep"],
                                                         pmin(q[, "pi1"], 1 - q[, "pi1"]), q[, "sdx"], N)
  f_ig <- if (!is.null(b_ig)) is_failed(b_ig) else NULL
  for (m in meth) {
    q <- t(arr[m, , ])
    failed <- is_failed(q)
    # causes of failure (mutually exclusive): the fit raised an error (no estimates); it stopped
    # without converging, at the iteration cap or on a numerical problem; it converged to a
    # degenerate solution (locations merged or a proportion below 1/N)
    cap <- if (m %in% c("par_ignore", "par_oracle", "ml_uniform")) 200 else 1000
    # an errored fit is stored with ok = 0 and NA estimates and iterations (full_study.R, run())
    err_ <- is.na(q[, "ok"]) | is.na(q[, "iter"]); nonconv <- !err_ & q[, "ok"] == 0
    row <- data.frame(id = s$id, k = s$k, part = s$part, H = s$H, n = s$n, N = N, sep = s$sep, pi1_true = s$pi1,
                      err = s$err, ranking = s$ranking, rho = s$rho, bandwidth = s$bandwidth, algorithm = s$algorithm,
                      method = m, reps = nrow(q), failed = sum(failed),
                      n_error = sum(err_), n_maxiter = sum(nonconv & q[, "iter"] >= cap),
                      n_numerical = sum(nonconv & q[, "iter"] < cap), n_degenerate = sum(failed & !err_ & !nonconv),
                      # the two degenerate cases (merged locations take precedence when both hold)
                      n_merged = sum(failed & !err_ & !nonconv & (!is.finite(q[, "sep"]) | q[, "sep"] < 0.05 * q[, "sdx"])),
                      n_smallpi = sum(failed & !err_ & !nonconv & is.finite(q[, "sep"]) & q[, "sep"] >= 0.05 * q[, "sdx"] &
                                      pmin(q[, "pi1"], 1 - q[, "pi1"]) < 1 / N),
                      n_estimates = sum(is.finite(q[, "pi1"])),
                      median_iter = stats::median(q[, "iter"], na.rm = TRUE), cell_seconds = o$seconds,
                      stringsAsFactors = FALSE)
    for (p in names(truth)) {
      a <- mc_summary(q[, p], truth[p])
      row[[paste0(p, "_bias")]] <- a["bias"]; row[[paste0(p, "_sd")]] <- a["sd"]
      row[[paste0(p, "_rmse")]] <- a["rmse"]; row[[paste0(p, "_rmse_se")]] <- a["rmse_se"]
      row[[paste0(p, "_rmse_ok")]] <- if (any(!failed)) mc_summary(q[!failed, p], truth[p])["rmse"] else NA
      for (bb in list(list("ignore", b_ig), list("mluniform", b_mu), list("parignore", b_pi))) {
        r <- if (is.null(bb[[2]]) || m == "srs") c(ratio = NA, se = NA) else paired_mse_ratio(q[, p], bb[[2]][, p], truth[p])
        row[[sprintf("%s_ratio_vs_%s", p, bb[[1]])]] <- r["ratio"]; row[[sprintf("%s_ratio_se_vs_%s", p, bb[[1]])]] <- r["se"]
      }
      # secondary: paired ratio vs rss_ignore on the replicates where NEITHER fit failed
      # (separates accuracy from failure rate; the two methods' failure sets differ)
      r <- if (is.null(b_ig) || m == "srs") c(n = NA, ratio = NA, se = NA) else {
        both <- !failed & !f_ig
        if (sum(both) > 10) paired_mse_ratio(q[both, p], b_ig[both, p], truth[p]) else c(n = sum(both), ratio = NA, se = NA)
      }
      row[[sprintf("%s_ratio_vs_ignore_bothok", p)]] <- r["ratio"]; row[[sprintf("%s_ratio_se_vs_ignore_bothok", p)]] <- r["se"]
      if (p == "pi1") row$n_bothok_vs_ignore <- r["n"]
      if (m == "srs" && !is.null(b_ig)) {                 # independent samples: ratio of MSEs, delta-method SE
        e1 <- (q[, p] - truth[p])^2; e0 <- (b_ig[, p] - truth[p])^2
        ok <- is.finite(e1) & is.finite(e0); r1 <- mean(e1[ok]) / mean(e0[ok])
        se <- r1 * sqrt(stats::var(e1[ok]) / sum(ok) / mean(e1[ok])^2 + stats::var(e0[ok]) / sum(ok) / mean(e0[ok])^2)
        row[[sprintf("%s_ratio_vs_ignore", p)]] <- r1; row[[sprintf("%s_ratio_se_vs_ignore", p)]] <- se
      }
    }
    row$a11_mean <- mean(q[, "a11"], na.rm = TRUE); row$a22_mean <- mean(q[, "a22"], na.rm = TRUE)
    row$a11_true <- A[1, 1]; row$a22_true <- A[2, 2]
    row$a11_rmse <- sqrt(mean((q[, "a11"] - A[1, 1])^2, na.rm = TRUE))
    rows[[length(rows) + 1]] <- row
  }
}
d <- do.call(rbind, rows); rownames(d) <- NULL
utils::write.csv(d, file.path(outdir, "full_summary.csv"), row.names = FALSE)
cat(sprintf("%d cells, %d rows written to %s\n", length(files), nrow(d), file.path(outdir, "full_summary.csv")))
