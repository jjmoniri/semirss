# Asymptotic variances per measured unit for a two-component normal location mixture
# under balanced RSS with known component law and known misplacement matrix A
# (section "How much can the ranks add?" of the manuscript).
#   rank   : full RSS likelihood              I_R^{-1}
#   ignore : i.i.d. likelihood on RSS data     sandwich A^{-1} B A^{-1}
#   srs    : i.i.d. likelihood on an SRS       A^{-1}
# Parameters theta = (pi1, mu1, mu2); sigma known.

rss_log_rank_factor <- function(x, r, p, m, s, H, A) {
  G  <- p * stats::pnorm(x, m[1], s) + (1 - p) * stats::pnorm(x, m[2], s)
  Gb <- p * stats::pnorm(x, m[1], s, lower.tail = FALSE) + (1 - p) * stats::pnorm(x, m[2], s, lower.tail = FALSE)
  lG <- log(pmax(G, 1e-300)); lGb <- log(pmax(Gb, 1e-300))
  hs <- seq_len(H); lc <- log(H) + lchoose(H - 1, hs - 1)
  z <- log(pmax(A[r, , drop = FALSE], 1e-300)) + outer(lG, hs - 1) + outer(lGb, H - hs) + rep(lc, each = length(x))
  mx <- apply(z, 1, max); mx + log(rowSums(exp(z - mx)))
}

asymptotic_variances <- function(pi1, mu, sigma, H, A, grid = 8001) {
  gfun <- function(x, p, m) p * stats::dnorm(x, m[1], sigma) + (1 - p) * stats::dnorm(x, m[2], sigma)
  ll <- function(th, x, r) {
    v <- log(gfun(x, th[1], th[2:3]))
    if (is.null(r)) v else v + rss_log_rank_factor(x, rep(r, length(x)), th[1], th[2:3], sigma, H, A)
  }
  grad <- function(x, r) { th <- c(pi1, mu); e <- 1e-5
    vapply(1:3, function(k) { a <- th; b <- th; a[k] <- a[k] + e; b[k] <- b[k] - e
      (ll(a, x, r) - ll(b, x, r)) / (2 * e) }, numeric(length(x))) }
  xs <- seq(min(mu) - 8 * sigma, max(mu) + 8 * sigma, length.out = grid); dx <- diff(xs[1:2])
  IR <- Ai <- M <- matrix(0, 3, 3)
  for (r in seq_len(H)) {
    w <- exp(log(gfun(xs, pi1, mu)) + rss_log_rank_factor(xs, rep(r, length(xs)), pi1, mu, sigma, H, A)) * dx
    Sr <- grad(xs, r); Si <- grad(xs, NULL)
    IR <- IR + crossprod(Sr * sqrt(w)) / H
    Ai <- Ai + crossprod(Si * sqrt(w)) / H
    m <- colSums(Si * w); M <- M + tcrossprod(m) / H
  }
  Ainv <- solve(Ai); B <- Ai - M
  out <- rbind(rank = diag(solve(IR)), ignore = diag(Ainv %*% B %*% Ainv), srs = diag(Ainv))
  colnames(out) <- c("pi1", "mu1", "mu2"); out
}
