# M-step for the misplacement matrix: maximise sum_{r,h} Phi[r,h] log alpha[r,h]
# over doubly stochastic matrices (optionally symmetric, as assumed in the thesis).

#' @param Phi H x H matrix of expected counts, Phi[r,h] = sum_i phi_i^{[r,h]}.
#' @param symmetric impose alpha = t(alpha) (thesis assumption) or only double stochasticity.
#' @return list(alpha, converged, iterations).
alpha_mstep <- function(Phi, symmetric = TRUE, tol = 1e-10, max_iter = 200) {
  H <- nrow(Phi)
  floor_val <- 1e-10 * sum(Phi) / H
  Phi <- pmax(Phi, floor_val)                           # keep the problem strictly feasible
  if (symmetric) {
    # KKT: alpha[r,h] = S[r,h] / (lam_r + lam_h), S = Phi + t(Phi); solve row sums = 1 for lam.
    S <- Phi + t(Phi)
    lam <- rowSums(S) / 2
    resid <- function(l) rowSums(S / outer(l, l, "+")) - 1
    Fv <- resid(lam); it <- 0
    while (max(abs(Fv)) > tol && it < max_iter) {
      it <- it + 1
      D <- S / outer(lam, lam, "+")^2
      J <- -D; diag(J) <- diag(J) - rowSums(D)
      step <- tryCatch(solve(J, -Fv), error = function(e) NULL)
      if (is.null(step)) break
      t <- 1; ok <- FALSE
      for (k in 1:40) {
        cand <- lam + t * step
        if (all(outer(cand, cand, "+") > 0)) {
          Fc <- resid(cand)
          if (max(abs(Fc)) < max(abs(Fv))) { ok <- TRUE; break }
        }
        t <- t / 2
      }
      if (!ok) break
      lam <- cand; Fv <- Fc
    }
    alpha <- S / outer(lam, lam, "+")
  } else {
    # KKT: alpha[r,h] = Phi[r,h] / (lam_r + nu_h); (lam, nu) defined up to a common shift.
    lam <- rowSums(Phi) / 2; nu <- rep(mean(lam), H)
    resid2 <- function(l, v) { A <- Phi / outer(l, v, "+"); c(rowSums(A) - 1, colSums(A) - 1) }
    Fv <- resid2(lam, nu); it <- 0
    while (max(abs(Fv)) > tol && it < max_iter) {
      it <- it + 1
      D <- Phi / outer(lam, nu, "+")^2
      J <- rbind(cbind(-diag(rowSums(D), H), -D), cbind(-t(D), -diag(colSums(D), H)))
      sv <- svd(J); pos <- sv$d > 1e-10 * sv$d[1]
      step <- -sv$v[, pos, drop = FALSE] %*% ((t(sv$u[, pos, drop = FALSE]) %*% Fv) / sv$d[pos])
      t <- 1; ok <- FALSE
      for (k in 1:40) {
        l2 <- lam + t * step[1:H]; v2 <- nu + t * step[H + 1:H]
        if (all(outer(l2, v2, "+") > 0)) {
          Fc <- resid2(l2, v2)
          if (max(abs(Fc)) < max(abs(Fv))) { ok <- TRUE; break }
        }
        t <- t / 2
      }
      if (!ok) break
      lam <- l2; nu <- v2; Fv <- Fc
    }
    alpha <- Phi / outer(lam, nu, "+")
  }
  list(alpha = alpha, converged = max(abs(Fv)) <= sqrt(tol), iterations = it)
}
