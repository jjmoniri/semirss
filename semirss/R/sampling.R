# Data generation: location-shifted mixtures, simple random samples, ranked set samples
# with Dell-Clutter judgment ranking, and the misplacement matrix implied by a ranking model.

#' Symmetric, zero-mean error distribution scaled to standard deviation `sigma`.
#' @param name "normal", "t5" (Student t, 5 d.f.) or "laplace".
#' @return list with r(n), d(u), p(u), name, sigma.
error_dist <- function(name = c("normal", "t5", "laplace"), sigma = 1) {
  name <- match.arg(name)
  stopifnot(is.numeric(sigma), length(sigma) == 1, sigma > 0)
  switch(name,
    normal = list(
      r = function(n) stats::rnorm(n, 0, sigma),
      d = function(u) stats::dnorm(u, 0, sigma),
      p = function(u) stats::pnorm(u, 0, sigma)),
    t5 = {
      s <- sigma / sqrt(5 / 3)                       # var(t_5) = 5/3
      list(r = function(n) s * stats::rt(n, 5),
           d = function(u) stats::dt(u / s, 5) / s,
           p = function(u) stats::pt(u / s, 5))
    },
    laplace = {
      b <- sigma / sqrt(2)                           # var = 2 b^2
      list(r = function(n) { e <- stats::rexp(n, 1 / b); ifelse(stats::runif(n) < 0.5, -e, e) },
           d = function(u) exp(-abs(u) / b) / (2 * b),
           p = function(u) ifelse(u < 0, 0.5 * exp(u / b), 1 - 0.5 * exp(-u / b)))
    }) -> out
  out$name <- name; out$sigma <- sigma
  out
}

# Within-row ranks of a matrix with few columns (ties broken by column order), vectorised.
row_ranks <- function(m) {
  H <- ncol(m); r <- matrix(1L, nrow(m), H)
  for (j in seq_len(H)) for (k in seq_len(H)) if (k != j)
    r[, j] <- r[, j] + (m[, k] < m[, j] | (m[, k] == m[, j] & k < j))
  r
}

#' Standard deviation of the mixture sum_j pi_j f(x - mu_j) when f has s.d. sigma.
mixture_sd <- function(pi, mu, sigma) {
  m <- sum(pi * mu)
  sqrt(sigma^2 + sum(pi * (mu - m)^2))
}

#' Simple random sample of size n from the mixture.
#' @return data.frame(x, z) with z the component label.
rmix_srs <- function(n, pi, mu, err) {
  stopifnot(length(pi) == length(mu), abs(sum(pi) - 1) < 1e-8)
  z <- sample.int(length(pi), n, replace = TRUE, prob = pi)
  data.frame(x = mu[z] + err$r(n), z = z)
}

#' Noise s.d. of the Dell-Clutter concomitant U = X + tau * eps that gives Cor(X, U) = rho.
#' `scale` is the s.d. of X ("population_sd", as described in the thesis text) or the
#' component s.d. ("component_sd", what the thesis code did; delivers a higher correlation).
dell_clutter_tau <- function(rho, pi, mu, sigma, scale = c("population_sd", "component_sd")) {
  scale <- match.arg(scale)
  stopifnot(rho > 0, rho <= 1)
  s <- if (scale == "population_sd") mixture_sd(pi, mu, sigma) else sigma
  s * sqrt((1 - rho^2) / rho^2)
}

#' Balanced ranked set sample: n cycles, set size H, one measured unit per set.
#' Each of the n*H sets holds H independent draws from the mixture; units are ranked on
#' U = X + tau * eps and the unit with judgment rank r is measured in the r-th set of a cycle.
#' @return data.frame(x, rank, z, true_rank, cycle); true_rank is the rank of x within its set.
rmix_rss <- function(n, H, pi, mu, err, rho = 1, noise_scale = "population_sd") {
  tau <- dell_clutter_tau(rho, pi, mu, err$sigma, noise_scale)
  nsets <- n * H
  z <- matrix(sample.int(length(pi), nsets * H, replace = TRUE, prob = pi), nsets, H)
  x <- matrix(mu[z] + err$r(nsets * H), nsets, H)
  u <- if (tau > 0) x + tau * stats::rnorm(nsets * H) else x
  r <- rep(seq_len(H), times = n)                       # judgment rank to measure in each set
  jr <- row_ranks(u)                                    # judgment ranks within set
  tr <- row_ranks(x)                                    # true ranks within set
  pick <- max.col(jr == r, ties.method = "first")
  idx <- cbind(seq_len(nsets), pick)
  data.frame(x = x[idx], rank = r, z = z[idx], true_rank = tr[idx],
             cycle = rep(seq_len(n), each = H))
}

#' Misplacement matrix implied by the ranking model, by Monte Carlo.
#' alpha[r, h] = P(the unit given judgment rank r is the h-th smallest of its set).
true_alpha <- function(H, pi, mu, err, rho, noise_scale = "population_sd", nsets = 2e5) {
  if (rho >= 1) return(diag(H))
  tau <- dell_clutter_tau(rho, pi, mu, err$sigma, noise_scale)
  z <- matrix(sample.int(length(pi), nsets * H, replace = TRUE, prob = pi), nsets, H)
  x <- matrix(mu[z] + err$r(nsets * H), nsets, H)
  u <- x + tau * stats::rnorm(nsets * H)
  jr <- row_ranks(u); tr <- row_ranks(x)
  a <- table(factor(jr, levels = seq_len(H)), factor(tr, levels = seq_len(H))) / nsets
  a <- unclass(a); dimnames(a) <- NULL
  (a + t(a)) / 2                                        # exchangeable sets: symmetric in expectation
}

#' Balanced ranked set sample generated FROM the constant-alpha (Bohn-Wolfe) ranking model:
#' the unit measured for judgment rank r is the h-th order statistic of its set, with h drawn
#' from row r of the doubly stochastic matrix A. Under this model the rank-aware likelihood is
#' correctly specified; under concomitant ranking (rmix_rss) it is not.
#' @return data.frame(x, rank, z, true_rank, cycle), as rmix_rss.
rmix_rss_bw <- function(n, H, pi, mu, err, A) {
  stopifnot(all(dim(A) == H), all(abs(rowSums(A) - 1) < 1e-8))
  nsets <- n * H
  r <- rep(seq_len(H), times = n)
  cum <- t(apply(A, 1, cumsum))
  h <- pmin(1L + rowSums(stats::runif(nsets) > cum[r, , drop = FALSE]), H)
  z <- matrix(sample.int(length(pi), nsets * H, replace = TRUE, prob = pi), nsets, H)
  x <- matrix(mu[z] + err$r(nsets * H), nsets, H)
  o <- t(apply(x, 1, order))                            # o[i, k] = column of the k-th smallest
  idx <- cbind(seq_len(nsets), o[cbind(seq_len(nsets), h)])
  data.frame(x = x[idx], rank = r, z = z[idx], true_rank = h, cycle = rep(seq_len(n), each = H))
}
