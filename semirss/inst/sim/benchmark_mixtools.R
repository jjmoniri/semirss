# Benchmark of the rank-ignoring fit RI-WM against mixtools::spEMsymloc.
# Run from the package root:  Rscript --vanilla inst/sim/benchmark_mixtools.R [part] [workers]
#   part = "A" (implementation check, matched settings), "B" (default settings, 36 sub-grid cells), or "AB"
# Data are regenerated exactly as in full_study.R (same seeds), so every comparison is paired with
# the main study; identity of the data is confirmed by matching the stored sample SD of each replicate.
# Requires mixtools (CRAN; version recorded in the output). Writes results/benchmark/.
args <- commandArgs(trailingOnly = TRUE)
part <- if (length(args) >= 1) args[1] else "AB"
workers <- if (length(args) >= 2) as.integer(args[2]) else 20L
root <- normalizePath(getwd()); stopifnot(file.exists(file.path(root, "R", "em.R")))
for (f in list.files(file.path(root, "R"), full.names = TRUE)) source(f)
.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
suppressPackageStartupMessages(library(mixtools))
outdir <- file.path("results", "benchmark"); dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
grid <- utils::read.csv(file.path("results", "full", "full_grid.csv"), stringsAsFactors = FALSE)

# data of replicate i of cell k, exactly as in full_study.R::one_rep (the SRS sample drawn there
# afterwards does not affect the RSS data)
make_data <- function(s, i) {
  set.seed(20261120L + 10000L * s$k + i)
  rmix_rss(s$n, s$H, c(s$pi1, 1 - s$pi1), c(0, s$mu2), error_dist(s$err, s$sigma), rho = s$rho)$x
}
# mixtools fit, classified with the same failure rule as the main study
fit_mix <- function(x, mu0, bw, eps, maxiter) {
  f <- tryCatch(spEMsymloc(x, mu0 = mu0, bw = bw, eps = eps, maxiter = maxiter), error = function(e) NULL)
  if (is.null(f)) return(c(pi1 = NA, mu1 = NA, mu2 = NA, iter = NA, ok = 0, sep = NA, sdx = sd(x), err = 1))
  lam <- as.matrix(f$lambda); if (ncol(lam) == 1) lam <- t(lam)
  mu <- as.matrix(f$mu); if (ncol(mu) == 1) mu <- t(mu)
  it <- nrow(lam)
  conv <- it < maxiter || (it > 1 && max(abs(c(lam[it, ] - lam[it - 1, ], mu[it, ] - mu[it - 1, ]))) < eps)
  o <- order(f$muhat)
  c(pi1 = f$lambdahat[o][1], mu1 = f$muhat[o][1], mu2 = f$muhat[o][2], iter = it, ok = as.numeric(conv),
    sep = diff(sort(f$muhat)), sdx = sd(x), err = 0)
}

cl <- parallel::makeCluster(workers)
parallel::clusterExport(cl, c("root", "make_data", "fit_mix"))
invisible(parallel::clusterEvalQ(cl, {
  for (f in list.files(file.path(root, "R"), full.names = TRUE)) source(f)
  .libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths())); suppressPackageStartupMessages(library(mixtools)) }))

## ---------------------------------------------------------------- Part A: implementation check
# matched settings: same starting centres, same fixed bandwidth bw.nrd0(x), tolerance 1e-8, cap 1,000
if (grepl("A", part)) {
  cellsA <- grid[grid$part == "main" & grid$H == 5 & grid$n == 18 & grid$pi1 == 0.4 & grid$sep %in% c(6, 4) &
                 grid$err %in% c("normal", "laplace") & grid$ranking %in% c("perfect", "dc") & grid$rho %in% c(1, 0.9), ]
  resA <- list()
  for (j in seq_len(nrow(cellsA))) {
    s <- cellsA[j, ]
    r <- parallel::parLapplyLB(cl, 1:200, function(i, s) {
      x <- make_data(s, i); bw0 <- stats::bw.nrd0(x); iv <- init_values(x)
      a <- fit_semimix(x, bandwidth = bw0, init = iv, control = fit_control(tol = 1e-8, max_iter = 1000))
      b <- fit_mix(x, mu0 = iv$mu, bw = bw0, eps = 1e-8, maxiter = 1000)
      c(semirss = c(pi1 = a$pi[1], mu1 = a$mu[1], mu2 = a$mu[2], iter = a$iterations, ok = as.numeric(a$status == "ok")),
        mixtools = b[c("pi1", "mu1", "mu2", "iter", "ok")])
    }, s = s)
    resA[[s$id]] <- do.call(rbind, r)
    cat(sprintf("Part A %-40s done\n", s$id))
  }
  saveRDS(list(cells = cellsA, results = resA, mixtools_version = as.character(packageVersion("mixtools"))),
          file.path(outdir, "partA.rds"))
}

## ---------------------------------------------------------------- Part B: default settings, 36 sub-grid cells
# spEMsymloc with its defaults (bw = bw.nrd0(x) fixed, eps = 1e-8, maxiter = 100), started from the
# same centres as RI-WM; compared with the saved RI-WM estimates of the main study (same data)
if (grepl("B", part)) {
  cellsB <- grid[grid$sub, ]
  for (j in seq_len(nrow(cellsB))) {
    s <- cellsB[j, ]
    rds <- file.path(outdir, paste0("partB_", s$id, ".rds"))
    if (file.exists(rds)) next
    main <- readRDS(file.path("results", "full", paste0("cell_", s$id, ".rds")))$estimates
    r <- parallel::parLapplyLB(cl, 1:1000, function(i, s) {
      x <- make_data(s, i); iv <- init_values(x)
      fit_mix(x, mu0 = iv$mu, bw = stats::bw.nrd0(x), eps = 1e-8, maxiter = 100)
    }, s = s)
    est <- do.call(rbind, r)
    same_data <- max(abs(est[, "sdx"] - main["rss_ignore", "sdx", ]))
    saveRDS(list(scenario = s, mixtools = est, ri_wm = t(main["rss_ignore", , ]), max_sd_difference = same_data,
                 mixtools_version = as.character(packageVersion("mixtools"))), rds)
    cat(sprintf("Part B %-40s done (data check: max |sd diff| = %.1e)\n", s$id, same_data))
  }
}
parallel::stopCluster(cl)
writeLines(c(capture.output(utils::sessionInfo()), "", paste("part:", part, " workers:", workers), paste("finished:", format(Sys.time()))),
           file.path(outdir, paste0("session_info_part", part, ".txt")))
