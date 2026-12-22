# Is a bone-density resampling illustration viable at larger N?  Diagnostic, not a result.
# Population: the 3,228 women in bonedata1.txt. RSS sets of H = 5 drawn with replacement and
# ranked on body weight (column weight2, the variable the thesis intended); SRS of the same size.
# Fit: rank-ignoring semi-parametric fit (centred bandwidth). Target: the same fit on the whole
# file (bmd_population_fit_part1.out): pi1 = 0.9259, mu = (0.6761, 0.9225).
# Run from the phase2/evidence/ folder:  Rscript --vanilla bmd_feasibility.R [reps] [workers]
# The bone-density data file read below is not distributed with this repository (see the
# top-level README.md); the saved output of this script is kept next to it.
args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 200L
workers <- if (length(args) >= 2) as.integer(args[2]) else 3L
proj <- normalizePath(file.path("..", ".."))
bd <- read.table(file.path(proj, "legacy/R_Codes/Real_Data_Analysis/RSS/H3_n30_RSS/bonedata1.txt"), sep = "\t", header = TRUE)
target <- c(pi1 = 0.9259, mu1 = 0.6761, mu2 = 0.9225)
cat(sprintf("Population N = %d; corr(BMD, weight) = %.3f\n", nrow(bd), cor(bd$x, bd$weight2)))

one <- function(i, N, H, bmd, w, proj) {   # (an argument named x clashes with parLapplyLB)
  x <- bmd
  for (f in list.files(file.path(proj, "semirss", "R"), full.names = TRUE)) source(f)
  set.seed(7000000 + 1000 * N + i)
  n <- N / H; P <- length(x)
  idx <- matrix(sample.int(P, N * H, replace = TRUE), N, H)          # N sets of H units
  r <- rep(seq_len(H), times = n)
  ord <- t(apply(matrix(w[idx], N, H) + runif(N * H, 0, 1e-6), 1, order))  # ties in weight broken at random
  pick <- idx[cbind(seq_len(N), ord[cbind(seq_len(N), r)])]
  x_rss <- x[pick]; x_srs <- x[sample.int(P, N, replace = TRUE)]
  fit <- function(v) { f <- tryCatch(fit_semimix(v), error = function(e) NULL)
    if (is.null(f)) return(c(NA, NA, NA, 0, NA, sd(v)))
    c(f$pi[1], f$mu, as.numeric(f$status == "ok"), f$separation, sd(v)) }
  rbind(rss = fit(x_rss), srs = fit(x_srs))
}
cl <- parallel::makeCluster(workers)
for (N in c(150, 300, 600)) {
  res <- simplify2array(parallel::parLapplyLB(cl, seq_len(reps), one, N = N, H = 5, bmd = bd$x, w = bd$weight2, proj = proj))
  cat(sprintf("\nN = %d (H = 5, n = %d), %d replicates\n", N, N / 5, reps))
  for (m in c("rss", "srs")) {
    q <- t(res[m, , ])
    fail <- is.na(q[, 4]) | q[, 4] != 1 | q[, 5] < 0.05 * q[, 6] | pmin(q[, 1], 1 - q[, 1]) < 1 / N
    ok <- !fail
    rm <- sqrt(colMeans((q[ok, 1:3, drop = FALSE] - rep(target, each = sum(ok)))^2))
    bias <- colMeans(q[ok, 1:3, drop = FALSE]) - target
    cat(sprintf("  %s: failed %3d/%d | non-failed: bias (%.4f, %.4f, %.4f) RMSE (%.4f, %.4f, %.4f)\n",
                m, sum(fail), reps, bias[1], bias[2], bias[3], rm[1], rm[2], rm[3]))
  }
}
parallel::stopCluster(cl)
