# How much can the judgment ranks add, at best?  Parametric benchmark with f KNOWN
# (normal, known sigma) and the misplacement matrix alpha KNOWN, on the same RSS data sets:
#   ignore : maximise the i.i.d. mixture likelihood   prod g(x)                          (ranks ignored)
#   rank   : maximise the RSS likelihood              prod sum_h alpha[r,h] g_(h:H)(x)   (ranks used)
# A semi-parametric rank-aware estimator must also estimate f (and alpha), so this is roughly
# the ceiling on what the ranks can add beyond the sampling design.  Diagnostic, not a result.
# Also reports asymptotic variance ratios by numerical integration (see asym_var).
# Run from the phase2/evidence/ folder:  Rscript --vanilla rank_information_bound.R [reps]
args <- commandArgs(trailingOnly = TRUE); reps <- if (length(args)) as.integer(args[1]) else 1000L
proj <- normalizePath(file.path("..", ".."))
for (f in list.files(file.path(proj, "semirss", "R"), full.names = TRUE)) source(f)

gfun  <- function(x, p, m, s) p * dnorm(x, m[1], s) + (1 - p) * dnorm(x, m[2], s)
Gfun  <- function(x, p, m, s) p * pnorm(x, m[1], s) + (1 - p) * pnorm(x, m[2], s)
Gbfun <- function(x, p, m, s) p * pnorm(x, m[1], s, lower.tail = FALSE) + (1 - p) * pnorm(x, m[2], s, lower.tail = FALSE)
# log of sum_h alpha[r,h] * Beta(h, H-h+1) density at G, vectorised over x, for ranks r
lrank <- function(x, r, p, m, s, H, A) {
  lG <- log(pmax(Gfun(x, p, m, s), 1e-300)); lGb <- log(pmax(Gbfun(x, p, m, s), 1e-300))
  hs <- seq_len(H); lc <- log(H) + lchoose(H - 1, hs - 1)
  z <- log(pmax(A[r, , drop = FALSE], 1e-300)) + outer(lG, hs - 1) + outer(lGb, H - hs) + rep(lc, each = length(x))
  mx <- apply(z, 1, max); mx + log(rowSums(exp(z - mx)))
}
nll_iid <- function(th, x, s) -sum(log(gfun(x, plogis(th[1]), th[2:3], s)))
nll_rss <- function(th, x, r, H, s, A) {
  p <- plogis(th[1]); -sum(log(gfun(x, p, th[2:3], s)) + lrank(x, r, p, th[2:3], s, H, A))
}
fit <- function(nll, theta0, ...) {   # (a formal named "start" would swallow s = by partial matching)
  o <- optim(theta0, nll, ..., method = "BFGS", control = list(reltol = 1e-12, maxit = 500))
  c(plogis(o$par[1]), o$par[2:3], o$convergence)
}

# Asymptotic variances per measured unit under balanced RSS with misplacement matrix A,
# by numerical integration over x within each judgment stratum r, whose density is
# sum_h A[r,h] g_(h:H)(x):
#   rank   : full RSS likelihood, avar = I_R^{-1},  I_R = (1/H) sum_r E_r[S_r S_r']
#   ignore : i.i.d. likelihood on RSS data, sandwich A^{-1} B A^{-1} with Ai = E_g[S S'] (the
#            stratum densities average to g because A is doubly stochastic) and B = (1/H) sum_r Var_r(S)
#   srs    : Ai^{-1}
asym_var <- function(pi, mu, s, H, A) {
  ll <- function(th, x, r) {
    v <- log(gfun(x, th[1], th[2:3], s))
    if (is.null(r)) v else v + lrank(x, rep(r, length(x)), th[1], th[2:3], s, H, A)
  }
  grad <- function(x, r) { th <- c(pi, mu); e <- 1e-5
    vapply(1:3, function(k) { a <- th; b <- th; a[k] <- a[k] + e; b[k] <- b[k] - e; (ll(a, x, r) - ll(b, x, r)) / (2 * e) }, numeric(length(x))) }
  xs <- seq(min(mu) - 8 * s, max(mu) + 8 * s, length.out = 8001); dx <- diff(xs[1:2])
  IR <- Ai <- M <- matrix(0, 3, 3)
  for (r in seq_len(H)) {
    w <- exp(log(gfun(xs, pi, mu, s)) + lrank(xs, rep(r, length(xs)), pi, mu, s, H, A)) * dx
    Sr <- grad(xs, r); Si <- grad(xs, NULL)
    IR <- IR + crossprod(Sr * sqrt(w)) / H
    Ai <- Ai + crossprod(Si * sqrt(w)) / H
    m  <- colSums(Si * w); M <- M + tcrossprod(m) / H
  }
  Ainv <- solve(Ai); B <- Ai - M
  list(rank = diag(solve(IR)), ignore = diag(Ainv %*% B %*% Ainv), srs = diag(Ainv))
}

set.seed(20261118)
cat("Parametric benchmark: f normal with known sigma = 0.5, alpha known, pi = 0.4, mu1 = 0\n")
cat("MSE ratio = MSE(rank) / MSE(ignore) on the same data sets; < 1 means the ranks help.\n\n")
cfgs <- list(c(3, 30, 3, 1), c(5, 18, 3, 1), c(5, 18, 1.5, 1), c(3, 30, 1.5, 1), c(5, 18, 1, 1),
             c(3, 30, 3, .9), c(5, 18, 3, .9), c(5, 18, 1.5, .9), c(3, 30, 3, .5), c(5, 18, 3, .5), c(5, 18, 1.5, .5))
for (cfg in cfgs) {
  H <- cfg[1]; n <- cfg[2]; mu2 <- cfg[3]; rho <- cfg[4]; s <- 0.5; pi <- c(0.4, 0.6); mu <- c(0, mu2); e <- error_dist("normal", s)
  A <- true_alpha(H, pi, mu, e, rho, nsets = 2e5)
  est <- array(NA_real_, c(reps, 2, 4))
  for (i in seq_len(reps)) {
    d <- rmix_rss(n, H, pi, mu, e, rho = rho)
    st <- c(qlogis(0.4), 0, mu2)                             # start at the truth: isolates efficiency from search
    est[i, 1, ] <- fit(nll_iid, st, x = d$x, s = s)
    est[i, 2, ] <- fit(nll_rss, st, x = d$x, r = d$rank, H = H, s = s, A = A)
  }
  ok <- est[, 1, 4] == 0 & est[, 2, 4] == 0
  truth <- c(0.4, 0, mu2)
  rat <- vapply(1:3, function(k) paired_mse_ratio(est[ok, 2, k], est[ok, 1, k], truth[k]), numeric(3))
  av <- asym_var(0.4, mu, s, H, A)
  cat(sprintf("H=%d n=%d mu2=%.1f (separation %.0f sigma) rho=%.1f (alpha11 %.2f) | reps used %d\n", H, n, mu2, mu2 / s, rho, A[1, 1], sum(ok)))
  cat(sprintf("   simulated MSE ratio  pi %.3f (%.3f)  mu1 %.3f (%.3f)  mu2 %.3f (%.3f)\n",
              rat[2, 1], rat[3, 1], rat[2, 2], rat[3, 2], rat[2, 3], rat[3, 3]))
  cat(sprintf("   asymptotic variance ratio rank / ignore         pi %.3f  mu1 %.3f  mu2 %.3f\n",
              av$rank[1] / av$ignore[1], av$rank[2] / av$ignore[2], av$rank[3] / av$ignore[3]))
  cat(sprintf("   asymptotic variance ratio ignore / SRS (design) pi %.3f  mu1 %.3f  mu2 %.3f\n\n",
              av$ignore[1] / av$srs[1], av$ignore[2] / av$srs[2], av$ignore[3] / av$srs[3]))
}
