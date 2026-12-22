# Full simulation study of the manuscript (design and methods as described there).
#
# Main grid, 504 cells: (H, n) in (3,30), (5,18), (5,30), (5,60); separation 6, 4, 3 sigma;
# pi1 = 0.4, 0.2; normal, t5, Laplace components; ranking perfect, concomitant (Dell-Clutter)
# with rho = 0.95, 0.9, 0.7, 0.5, and constant-alpha (Bohn-Wolfe) generation with alpha matched
# to rho = 0.9 and 0.7.
# Methods fitted to the SAME ranked set sample in every replicate:
#   rss_ignore   rank-ignoring fit, weighted-mean location update (co-primary)
#   thesis_est   thesis algorithm, pi update eq. (3.51) with nH^2, alpha estimated
#   thesis_id    thesis algorithm, alpha fixed at the identity (assumes perfect ranking)
#   par_ignore   f known, i.i.d. likelihood (parametric, ranks ignored)
#   par_oracle   f known, alpha true, full RSS likelihood (parametric ceiling)
#   ml_uniform   rank-ignoring fit, likelihood-type location update (co-primary; sub-grid only:
#                H = 5, N = 90 and 150, separation 6 and 4, pi1 = 0.4, rho = 1, 0.9, 0.7)
# and to an independent simple random sample of the same size:
#   srs          rank-ignoring fit, weighted-mean update
# Sensitivity cells (appended): pooled bandwidth rule; stochastic algorithm with averaging.
# Nothing is dropped; failures are flagged for every method.
#
# Run from the package root:
#   Rscript --vanilla inst/sim/full_study.R [reps] [workers] [outdir] [filter]
# filter: comma-separated laws and/or parts, e.g. "normal" or "t5,laplace" or "sens"; "all" runs
# everything. Finished cells are skipped (resume). Seeds depend only on the cell's position in
# the fixed grid below, so cells can be run in any order and in separate sessions.
args <- commandArgs(trailingOnly = TRUE)
reps    <- if (length(args) >= 1) as.integer(args[1]) else 1000L
workers <- if (length(args) >= 2) as.integer(args[2]) else max(1L, parallel::detectCores() - 4L)
outdir  <- if (length(args) >= 3) args[3] else file.path("results", "full")
filt    <- if (length(args) >= 4) strsplit(args[4], ",")[[1]] else "all"
root <- normalizePath(getwd())
stopifnot(file.exists(file.path(root, "R", "em.R")))
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
for (f in list.files(file.path(root, "R"), full.names = TRUE)) source(f)

## ------------------------------------------------------------------ fixed grid (never reorder;
## append new cells at the end so that existing seeds are unchanged)
sizes <- data.frame(H = c(3, 5, 5, 5), n = c(30, 18, 30, 60))
rankings <- data.frame(ranking = c("perfect", "dc", "dc", "dc", "dc", "bw", "bw"),
                       rho = c(1, 0.95, 0.9, 0.7, 0.5, 0.9, 0.7), stringsAsFactors = FALSE)
main <- expand.grid(rk = seq_len(nrow(rankings)), err = c("normal", "t5", "laplace"), pi1 = c(0.4, 0.2),
                    sep = c(6, 4, 3), sz = seq_len(nrow(sizes)), stringsAsFactors = FALSE)
main <- data.frame(part = "main", H = sizes$H[main$sz], n = sizes$n[main$sz], sep = main$sep, pi1 = main$pi1,
                   err = main$err, ranking = rankings$ranking[main$rk], rho = rankings$rho[main$rk],
                   bandwidth = "centred", algorithm = "deterministic", stringsAsFactors = FALSE)
main$sub <- main$H == 5 & main$n %in% c(18, 30) & main$sep %in% c(6, 4) & main$pi1 == 0.4 &
            main$ranking %in% c("perfect", "dc") & main$rho %in% c(1, 0.9, 0.7)
sens <- expand.grid(sep = c(6, 4, 3), rho = c(1, 0.9), variant = c("pooled", "stochastic"), stringsAsFactors = FALSE)
sens <- data.frame(part = "sens", H = 5, n = 18, sep = sens$sep, pi1 = 0.4, err = "normal",
                   ranking = ifelse(sens$rho == 1, "perfect", "dc"), rho = sens$rho,
                   bandwidth = ifelse(sens$variant == "pooled", "pooled", "centred"),
                   algorithm = ifelse(sens$variant == "stochastic", "stochastic", "deterministic"),
                   sub = FALSE, stringsAsFactors = FALSE)
grid <- rbind(main, sens)
grid$sigma <- 0.5; grid$mu2 <- grid$sep * grid$sigma
grid$k <- seq_len(nrow(grid))
grid$id <- sprintf("%s%03d_H%d_n%d_sep%g_pi%g_%s_%s%g%s", ifelse(grid$part == "main", "M", "S"), grid$k, grid$H, grid$n,
                   grid$sep, grid$pi1, grid$err, grid$ranking, grid$rho,
                   ifelse(grid$bandwidth != "centred", "_bwpooled", ifelse(grid$algorithm != "deterministic", "_stoch", "")))
utils::write.csv(grid, file.path(outdir, "full_grid.csv"), row.names = FALSE)
stopifnot(sum(grid$part == "main") == 504, sum(grid$sub) == 36)

# filter tokens: laws (normal, t5, laplace), parts (main, sens), total sizes (N90, N150, N300),
# explicit cells (k17). Within a type the tokens are OR-ed, across types AND-ed; explicit cells are added.
sel <- function(vals, tokens) if (length(tokens)) vals %in% tokens else rep(TRUE, length(vals))
run_cells <- if (identical(filt, "all")) grid$k else {
  keep <- sel(grid$err, intersect(filt, c("normal", "t5", "laplace"))) & sel(grid$part, intersect(filt, c("main", "sens"))) &
          sel(paste0("N", grid$H * grid$n), grep("^N[0-9]+$", filt, value = TRUE))
  if (!length(setdiff(filt, grep("^k[0-9]+$", filt, value = TRUE)))) keep[] <- FALSE   # only explicit cells given
  sort(union(grid$k[keep], grid$k[paste0("k", grid$k) %in% filt]))
}

## ------------------------------------------------------------------ one replicate
one_rep <- function(i, s, A) {
  set.seed(20261120L + 10000L * s$k + i)
  pi <- c(s$pi1, 1 - s$pi1); mu <- c(0, s$mu2); e <- error_dist(s$err, s$sigma); H <- s$H
  d <- if (s$ranking == "bw") rmix_rss_bw(s$n, H, pi, mu, e, A) else rmix_rss(s$n, H, pi, mu, e, rho = s$rho)
  x_srs <- rmix_srs(s$n * H, pi, mu, e)$x
  Uh <- matrix(1 / H, H, H)
  run <- function(x, ..., ctl = fit_control()) {
    f <- tryCatch(fit_semimix(x, ..., algorithm = s$algorithm, bandwidth = s$bandwidth, control = ctl),
                  error = function(err) NULL)
    if (is.null(f)) return(c(pi1 = NA, mu1 = NA, mu2 = NA, a11 = NA, a22 = NA, iter = NA, ok = 0, sep = NA, bw = NA, sdx = stats::sd(x)))
    a <- if (is.null(f$alpha)) c(NA, NA) else c(f$alpha[1, 1], f$alpha[2, 2])
    c(pi1 = f$pi[1], mu1 = f$mu[1], mu2 = f$mu[2], a11 = a[1], a22 = a[2], iter = f$iterations,
      ok = as.numeric(f$status == "ok"), sep = f$separation, bw = f$bw, sdx = stats::sd(x))
  }
  ml <- function(...) run(d$x, rank = d$rank, H = H, pi_update = "rank", ml_step = TRUE,
                          ctl = fit_control(max_iter = 200), ...)       # iteration cap of 200 for the likelihood-step fits
  out <- rbind(rss_ignore = run(d$x),
               thesis_est = run(d$x, rank = d$rank, H = H, pi_update = "rank"),
               thesis_id  = run(d$x, rank = d$rank, H = H, pi_update = "rank", alpha = "fixed", alpha0 = diag(H)),
               par_ignore = ml(alpha = "fixed", alpha0 = Uh, f_known = e),
               par_oracle = ml(alpha = "fixed", alpha0 = A, f_known = e),
               srs        = run(x_srs))
  if (isTRUE(s$sub)) out <- rbind(out, ml_uniform = ml(alpha = "fixed", alpha0 = Uh))
  out
}

## ------------------------------------------------------------------ run
cl <- parallel::makeCluster(workers)
parallel::clusterExport(cl, c("root", "one_rep"))
invisible(parallel::clusterEvalQ(cl, for (f in list.files(file.path(root, "R"), full.names = TRUE)) source(f)))
t0 <- Sys.time(); done <- 0L
for (k in run_cells) {
  s <- grid[k, ]
  rds <- file.path(outdir, paste0("cell_", s$id, ".rds"))
  if (file.exists(rds) && dim(readRDS(rds)$estimates)[3] == reps) next
  t1 <- Sys.time()
  set.seed(999L + k)
  # true misplacement matrix: Dell-Clutter alpha at rho (also the alpha used to GENERATE the bw cells)
  A <- true_alpha(s$H, c(s$pi1, 1 - s$pi1), c(0, s$mu2), error_dist(s$err, s$sigma), s$rho, nsets = 2e5)
  res <- parallel::parLapplyLB(cl, seq_len(reps), one_rep, s = s, A = A)
  saveRDS(list(scenario = s, true_alpha = A, estimates = simplify2array(res),
               seconds = as.numeric(difftime(Sys.time(), t1, units = "secs"))), rds)
  done <- done + 1L
  cat(sprintf("[%s] %-48s %5.1f min (cell %d of %d this run), elapsed %.1f h\n", format(Sys.time(), "%d %H:%M"), s$id,
              as.numeric(difftime(Sys.time(), t1, units = "mins")), done, length(run_cells),
              as.numeric(difftime(Sys.time(), t0, units = "hours"))))
}
parallel::stopCluster(cl)
writeLines(c(capture.output(utils::sessionInfo()), "", paste("reps:", reps, " workers:", workers, " filter:", paste(filt, collapse = ",")),
             paste("finished:", format(Sys.time()))), file.path(outdir, paste0("session_info_", paste(filt, collapse = "_"), ".txt")))
