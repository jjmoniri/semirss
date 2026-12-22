# Independent numerical checks of the Chapter 3 results the estimator rests on.
# Run from the phase2/evidence/ folder:  Rscript --vanilla lemma_checks.R
set.seed(20261118)
pi <- c(0.4, 0.6); mu <- c(0, 1.5); sg <- 0.5; H <- 4
f <- function(u) dnorm(u, 0, sg); Fc <- function(u) pnorm(u, 0, sg)
g <- function(x) pi[1] * f(x - mu[1]) + pi[2] * f(x - mu[2])
G <- function(x) pi[1] * Fc(x - mu[1]) + pi[2] * Fc(x - mu[2])
Fb <- function(u) pnorm(u, 0, sg, lower.tail = FALSE)                    # 1 - F without cancellation
Gb <- function(x) pi[1] * Fb(x - mu[1]) + pi[2] * Fb(x - mu[2])
gos <- function(x, h) H * choose(H - 1, h - 1) * g(x) * G(x)^(h - 1) * (1 - G(x))^(H - h)
A <- matrix(runif(H * H), H, H); A <- A + t(A)
for (k in 1:500) { A <- A / rowSums(A); A <- (A + t(A)) / 2 }          # symmetric doubly stochastic
cat("row sums of alpha:", round(rowSums(A), 8), "\n\n")

cat("1. Lemma 3.3 (marginalising the complete-data density over Z, W, V), M = 2\n")
worst <- 0
for (x in c(-0.4, 0.6, 1.1, 2.3)) for (r in 1:H) for (h in 1:H) {
  tot <- 0
  for (z in 1:2) for (w1 in 0:(h - 1)) for (v1 in 0:(H - h)) {
    w <- c(w1, h - 1 - w1); v <- c(v1, H - h - v1)
    tot <- tot + A[r, h] * H * choose(H - 1, h - 1) * choose(h - 1, w1) * choose(H - h, v1) *
      pi[z] * f(x - mu[z]) * prod((pi * Fc(x - mu))^w) * prod((pi * (1 - Fc(x - mu)))^v)
  }
  worst <- max(worst, abs(tot - A[r, h] * gos(x, h)) / (A[r, h] * gos(x, h)))
}
cat(sprintf("   largest relative difference over 64 (x, r, h) combinations: %.2e\n\n", worst))

cat("2. Lemma 3.4, component by component, by numerical integration (imperfect ranking)\n")
cat("   lhs = sum_r sum_h E[Delta W_j S(X_[r])],  rhs = H(H-1) pi_j E[S(X) F(X - mu_j)]\n")
S <- function(x) sin(x) + x^2 / 3
for (j in 1:2) {
  lhs <- 0
  for (r in 1:H) for (h in 1:H)
    lhs <- lhs + integrate(function(x) S(x) * (h - 1) * pi[j] * Fc(x - mu[j]) / G(x) * A[r, h] * gos(x, h), -6, 8, rel.tol = 1e-10)$value
  rhs <- H * (H - 1) * pi[j] * integrate(function(x) S(x) * Fc(x - mu[j]) * g(x), -6, 8, rel.tol = 1e-10)$value
  lhsV <- 0
  for (r in 1:H) for (h in 1:H)
    lhsV <- lhsV + integrate(function(x) S(x) * (H - h) * pi[j] * Fb(x - mu[j]) / Gb(x) * A[r, h] * gos(x, h), -6, 8, rel.tol = 1e-10)$value
  rhsV <- H * (H - 1) * pi[j] * integrate(function(x) S(x) * Fb(x - mu[j]) * g(x), -6, 8, rel.tol = 1e-10)$value
  cat(sprintf("   j = %d  (a) lhs %.8f rhs %.8f   (b) lhs %.8f rhs %.8f\n", j, lhs, rhs, lhsV, rhsV))
}

cat("\n3. Lemma 3.4(a) by direct simulation of complete sets (perfect ranking, real latent counts)\n")
nsets <- 4e5
z <- matrix(sample(1:2, nsets * H, TRUE, pi), nsets, H); x <- matrix(mu[z] + rnorm(nsets * H, 0, sg), nsets, H)
for (j in 1:2) {
  acc <- 0
  for (a in 1:H) { smaller_j <- rowSums((x < x[, a]) & (z == j)); acc <- acc + mean(smaller_j * S(x[, a])) }
  rhs <- H * (H - 1) * pi[j] * integrate(function(t) S(t) * Fc(t - mu[j]) * g(t), -6, 8)$value
  cat(sprintf("   j = %d  simulated lhs %.4f   rhs %.4f\n", j, acc, rhs))
}

cat("\n4. The W and V terms of the location score (thesis eq. 3.52) have equal expectations\n")
for (j in 1:2) {
  dF <- function(x) -f(x - mu[j])                                      # d/dmu_j F(x - mu_j)
  tW <- 0; tV <- 0
  for (r in 1:H) for (h in 1:H) {
    tW <- tW + integrate(function(x) dF(x) / Fc(x - mu[j]) * (h - 1) * pi[j] * Fc(x - mu[j]) / G(x) * A[r, h] * gos(x, h), -6, 8, rel.tol = 1e-10)$value
    tV <- tV + integrate(function(x) dF(x) / Fb(x - mu[j]) * (H - h) * pi[j] * Fb(x - mu[j]) / Gb(x) * A[r, h] * gos(x, h), -6, 8, rel.tol = 1e-10)$value
  }
  cat(sprintf("   j = %d  E[W term] %.8f   E[V term] %.8f   difference %.1e\n", j, tW, tV, tW - tV))
}
cat("   so dropping both leaves an unbiased estimating equation: the modified M-step is justified\n")
cat("   as an estimating-equation argument, not as maximisation of Q.\n")

cat("\n5. Constant in the mixing-proportion update (thesis eq. 3.51)\n")
x0 <- 0.9; tot <- 0
for (h in 1:H) {
  tau <- pi * f(x0 - mu) / g(x0); beta <- (h - 1) * pi * Fc(x0 - mu) / G(x0); gam <- (H - h) * pi * (1 - Fc(x0 - mu)) / (1 - G(x0))
  cat(sprintf("   h = %d: sum over components of (tau + beta + gamma) = %.6f\n", h, sum(tau + beta + gam)))
}
cat(sprintf("   = H = %d for every h, and sum_h phi = 1, so the total over the sample is n*H*H:\n", H))
cat("   the divisor must be n H^2 (the thesis prints n H^3, which makes the proportions sum to 1/H).\n")

cat("\n6. Rank information in the component LABELS alone (well-separated components, perfect ranking)\n")
cat("   Stratum r has P(component 1) = p_r(pi) = P(Bin(H, pi) >= r). This counts only what the labels\n")
cat("   say about pi and ignores what the position of x within its component says through G(x), so it\n")
cat("   is NOT a bound on the gain from ranks. The full parametric benchmark is rank_information_bound.R.\n")
for (HH in c(3, 5)) for (p in c(0.4, 0.2)) {
  r <- 1:HH; pr <- pbinom(r - 1, HH, p, lower.tail = FALSE)
  dpr <- HH * dbinom(r - 1, HH - 1, p)                                 # d p_r / d pi
  v_mean <- sum(pr * (1 - pr)) / HH^2                                  # n * Var(sample proportion), balanced RSS
  v_mle <- 1 / sum(dpr^2 / (pr * (1 - pr)))                            # n * inverse Fisher information
  cat(sprintf("   H = %d, pi = %.1f: n*Var(proportion ignoring ranks) %.5f | n*Var(labels + ranks MLE) %.5f | ratio %.3f | n*Var(SRS proportion, n*H units) %.5f\n",
              HH, p, v_mean, v_mle, v_mle / v_mean, p * (1 - p) / HH * 1))
}
cat("   (SRS column: variance of the proportion from n*H independent units, times n.)\n")
cat("   Correction, 18 Nov 2026: reading these ratios as 'ranks can add only 1-3%' was wrong. With f and\n")
cat("   alpha known, the full RSS likelihood gains 4-17% for pi and 11-18% for mu at rho = 1 (asymptotic).\n")
