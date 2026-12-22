# EM-type estimation of a location-shifted symmetric mixture g(x) = sum_j pi_j f(x - mu_j)
# from a simple random sample or a balanced ranked set sample with imperfect ranking.
#
# One routine serves every variant so that methods differ only in the documented switches:
#   pi_update = "srs"   pi_j = mean_k tau_kj                       (ranks ignored)
#   pi_update = "rank"  thesis eq. (3.51) with the constant n H^2  (rank-aware)
# The mu update is the moment form of thesis eq. (3.53) and f is a symmetrised kernel
# estimate from the centred data; by Lemma 3.4 of the thesis neither uses the ranks.
#   ml_step = TRUE      (pi, mu) maximise the observed RSS log-likelihood with the current
#                       kernel estimate of f (and its exact integral F) and the current alpha
#                       held fixed: the ranks then inform pi AND mu. Not in the thesis.

#' Deterministic starting values: 1-D Lloyd k-means from quantile centres.
#' Invariant to the order of x.
init_values <- function(x, M = 2) {
  cen <- as.numeric(stats::quantile(x, (2 * seq_len(M) - 1) / (2 * M), names = FALSE))
  for (it in 1:100) {
    cl <- max.col(-abs(outer(x, cen, "-")), ties.method = "first")
    new <- vapply(seq_len(M), function(j) if (any(cl == j)) mean(x[cl == j]) else cen[j], 0)
    if (max(abs(new - cen)) < 1e-12) break
    cen <- new
  }
  o <- order(cen); cen <- cen[o]; cl <- match(cl, o)
  pi <- tabulate(cl, M) / length(x)
  pi <- pmax(pi, 1 / length(x)); pi <- pi / sum(pi)
  sigma <- sqrt(mean((x - cen[cl])^2))
  if (!is.finite(sigma) || sigma <= 0) sigma <- stats::sd(x)
  list(pi = pi, mu = cen, sigma = sigma)
}

#' Observed-data log-likelihood of a ranked set sample (thesis eq. 3.9-3.10) for given
#' component density `dens` and CDF `cdf` (functions of the centred argument).
rss_loglik <- function(x, rank, H, pi, mu, alpha, dens, cdf) {
  U <- outer(x, mu, "-")
  g <- as.vector(dens(U) %*% pi); G <- as.vector(cdf(U) %*% pi)
  G <- pmin(pmax(G, 1e-12), 1 - 1e-12)
  B <- vapply(seq_len(H), function(h) stats::dbeta(G, h, H - h + 1), G)
  sum(log(g) + log(rowSums(alpha[rank, , drop = FALSE] * B)))
}

# Observed RSS log-likelihood from component densities fU = f(x - mu_j), CDFs FU = F(x - mu_j)
# and upper tails FbU = 1 - F(x - mu_j) (passed separately to avoid cancellation).
rss_ll_from <- function(fU, FU, FbU, pi, rank, H, alpha) {
  N <- nrow(fU)
  g <- as.vector(fU %*% pi); lG <- log(pmax(as.vector(FU %*% pi), 1e-300))
  lGb <- log(pmax(as.vector(FbU %*% pi), 1e-300))
  lc <- log(H) + lchoose(H - 1, seq_len(H) - 1)
  lB <- outer(lG, seq_len(H) - 1) + outer(lGb, H - seq_len(H)) + rep(lc, each = N)
  la <- log(pmax(alpha[rank, , drop = FALSE], 0))
  z <- la + lB; mx <- apply(z, 1, max)
  sum(log(g) + mx + log(rowSums(exp(z - mx))))
}

#' Negative observed RSS log-likelihood and its gradient in th = (logits of pi[-1], mu),
#' for component functions supplied by comp(mu) = list(f, d = f', F, Fb = 1 - F) at x - mu_j.
#' d l/d pi_j  = sum_i [f_ij/g_i + (hbar_i - 1) F_ij/G_i + (H - hbar_i) Fb_ij/Gb_i]
#' d l/d mu_j  = pi_j sum_i [-f'_ij/g_i - (hbar_i - 1) f_ij/G_i + (H - hbar_i) f_ij/Gb_i]
#' with hbar_i the posterior mean of the true rank of unit i.
rss_plugin_negll <- function(th, comp, rank, H, M, alpha) {
  p_ <- exp(c(0, th[seq_len(M - 1)])); p_ <- p_ / sum(p_)
  cc <- comp(th[M - 1 + seq_len(M)]); N <- nrow(cc$f)
  g <- as.vector(cc$f %*% p_); G <- pmax(as.vector(cc$F %*% p_), 1e-300); Gb <- pmax(as.vector(cc$Fb %*% p_), 1e-300)
  lc <- log(H) + lchoose(H - 1, seq_len(H) - 1)
  z <- log(pmax(alpha[rank, , drop = FALSE], 0)) + outer(log(G), seq_len(H) - 1) + outer(log(Gb), H - seq_len(H)) + rep(lc, each = N)
  mx <- apply(z, 1, max); ez <- exp(z - mx); se <- rowSums(ez)
  hb <- as.vector((ez / se) %*% seq_len(H))
  v <- -sum(log(g) + mx + log(se))
  dpi <- colSums(cc$f / g + (hb - 1) * cc$F / G + (H - hb) * cc$Fb / Gb)
  dmu <- p_ * colSums(-cc$d / g - (hb - 1) * cc$f / G + (H - hb) * cc$f / Gb)
  J <- diag(p_, M) - tcrossprod(p_)
  gr <- -c((J %*% dpi)[-1], dmu)
  list(v = if (is.finite(v)) v else 1e100, gr = gr)   # a non-finite gradient is caught by the caller
}

fit_control <- function(tol = 1e-6, max_iter = 1000,          # deterministic algorithm
                        n_iter = 300, burn_in = 100,          # stochastic, fixed-length run
                        stop_rule = c("fixed", "thesis"), eps = 1e-3,  # stochastic stopping
                        alpha_start_diag = 0.6, trace = FALSE,
                        alpha_inner = NULL) {                 # alpha EM steps per outer iteration;
  # NULL = 1 for the thesis algorithm, 500 (to convergence) with ml_step. Iterating alpha to its
  # maximiser at the current (pi, mu, f) is an ECM cycle: same fixed point, fewer outer iterations.
  list(tol = tol, max_iter = max_iter, n_iter = n_iter, burn_in = burn_in,
       stop_rule = match.arg(stop_rule), eps = eps, alpha_start_diag = alpha_start_diag,
       trace = trace, alpha_inner = alpha_inner)
}

#' Fit the semi-parametric location-shifted mixture.
#'
#' @param x observations.
#' @param rank judgment ranks in 1..H (NULL for a simple random sample).
#' @param H set size (required when `rank` is given).
#' @param M number of components.
#' @param pi_update "srs" or "rank" (see file header). "rank" needs `rank` and `H`.
#' @param alpha "estimate" (doubly stochastic M-step) or "fixed" (keep `alpha0`).
#' @param alpha0 starting or fixed misplacement matrix.
#' @param alpha_symmetric impose symmetry on the estimated alpha (thesis assumption).
#' @param algorithm "deterministic" (posterior-weighted kernel estimate, run to convergence)
#'   or "stochastic" (labels drawn at each iteration, as in the thesis and Bordes et al.).
#' @param bandwidth "centred", "pooled", "formula" or a number; see `bandwidth()`.
#' @param f_known optional list(d, p): known component density and CDF. Skips the kernel
#'   step; used for testing against the parametric likelihood.
#' @param ml_step with pi_update = "rank": update (pi, mu) by maximising the observed RSS
#'   log-likelihood given the current f estimate and alpha (see file header).
#' @param fix_mu optional vector: hold the locations fixed (testing).
#' @param init optional list(pi, mu, sigma) of starting values.
#' @return list(pi, mu, alpha, bw, iterations, converged, status, separation, tau, kde, trace).
#'   `status` is "ok", "max_iter", "numerical" or "ml_step_failed"; estimates are always returned so that
#'   failures can be counted rather than dropped.
fit_semimix <- function(x, rank = NULL, H = NULL, M = 2,
                        pi_update = c("srs", "rank"),
                        alpha = c("estimate", "fixed"), alpha0 = NULL, alpha_symmetric = TRUE,
                        algorithm = c("deterministic", "stochastic"),
                        bandwidth = "centred", f_known = NULL, fix_mu = NULL,
                        init = NULL, control = fit_control(), ml_step = FALSE) {
  pi_update <- match.arg(pi_update); alpha_mode <- match.arg(alpha); algorithm <- match.arg(algorithm)
  x <- as.numeric(x); N <- length(x)
  stopifnot(N > M, all(is.finite(x)))
  bw_rule <- bandwidth          # calls to bandwidth() below still find the function
  if (ml_step) stopifnot(pi_update == "rank", is.null(fix_mu))
  if (pi_update == "rank") {
    stopifnot(!is.null(rank), !is.null(H), length(rank) == N, all(rank %in% seq_len(H)))
    if (is.null(alpha0)) {
      d <- control$alpha_start_diag
      alpha0 <- matrix((1 - d) / (H - 1), H, H); diag(alpha0) <- d
    }
    stopifnot(all(dim(alpha0) == H), max(abs(rowSums(alpha0) - 1)) < 1e-6, max(abs(colSums(alpha0) - 1)) < 1e-6)
  }
  if (is.null(init)) init <- init_values(x, M)
  pi <- init$pi; mu <- if (is.null(fix_mu)) init$mu else fix_mu
  al <- alpha0

  # posterior probabilities under a normal working model, used only to build the first f
  tau <- stats::dnorm(outer(x, mu, "-"), 0, init$sigma) * rep(pi, each = N)
  tau <- tau / pmax(rowSums(tau), .Machine$double.xmin)

  make_kde <- function(tau, mu) {
    if (algorithm == "stochastic") {
      z <- 1L + rowSums(stats::runif(N) > t(apply(tau, 1, cumsum))[, -M, drop = FALSE])
      cen <- x - mu[z]; w <- rep(1 / N, N)
    } else {
      cen <- as.vector(outer(x, mu, "-")); w <- as.vector(tau) / N
    }
    h <- bandwidth(bw_rule, x, resid = cen, w = w)
    list(cen = cen, w = w, h = h)
  }
  kde <- if (is.null(f_known)) make_kde(tau, mu) else NULL

  max_it <- if (algorithm == "stochastic" && control$stop_rule == "fixed") control$n_iter else control$max_iter
  tr <- if (control$trace || algorithm == "stochastic") matrix(NA_real_, max_it, 2 * M) else NULL
  al_sum <- if (!is.null(al)) al * 0 else NULL; n_avg <- 0
  status <- "max_iter"; converged <- FALSE; it <- 0; hbar <- NULL

  while (it < max_it) {
    it <- it + 1
    # ---- E-step at the current (pi, mu, f, alpha)
    U <- outer(x, mu, "-")
    if (is.null(f_known)) { ev <- sym_kde(U, kde$cen, kde$w, kde$h, need_F = pi_update == "rank"); fU <- ev$f; FU <- ev$F }
    else { fU <- f_known$d(U); FU <- f_known$p(U) }
    num <- fU * rep(pi, each = N)
    g <- rowSums(num)
    if (any(!is.finite(g)) || any(g <= 0)) { status <- "numerical"; break }
    tau <- num / g
    # ---- M-step
    if (pi_update == "rank") {
      Gj <- FU * rep(pi, each = N)                     # pi_j F(x - mu_j)
      G <- pmin(pmax(rowSums(Gj), 1e-12), 1 - 1e-12)
      Gbj <- (1 - FU) * rep(pi, each = N)
      B <- vapply(seq_len(H), function(h) stats::dbeta(G, h, H - h + 1), G)
      phi <- al[rank, , drop = FALSE] * B
      phi <- phi / rowSums(phi)
      hbar <- as.vector(phi %*% seq_len(H))            # posterior mean of the true rank
      # eq. (3.51): expected numbers of set members from component j, divided by N * H
      pi_new <- colSums(tau + (hbar - 1) * Gj / G + (H - hbar) * Gbj / (1 - G)) / (N * H)
      if (alpha_mode == "estimate") {
        # one EM step for alpha; with ml_step, iterate alpha to its maximiser for the current
        # (pi, mu, f) instead (an ECM cycle), which cuts the number of outer iterations
        n_inner <- if (!is.null(control$alpha_inner)) control$alpha_inner else if (ml_step) 500 else 1
        al_new <- al
        for (k in seq_len(n_inner)) {
          ph <- al_new[rank, , drop = FALSE] * B; ph <- ph / rowSums(ph)
          Phi <- rowsum(ph, rank, reorder = TRUE)
          if (nrow(Phi) < H) { P2 <- matrix(0, H, H); P2[as.integer(rownames(Phi)), ] <- Phi; Phi <- P2 }
          al_next <- alpha_mstep(Phi, symmetric = alpha_symmetric)$alpha
          d_al <- max(abs(al_next - al_new)); al_new <- al_next
          if (d_al < 1e-9) break
        }
      } else al_new <- al
    } else {
      pi_new <- colMeans(tau); al_new <- al
    }
    pi_new <- pi_new / sum(pi_new)
    mu_new <- if (is.null(fix_mu)) colSums(tau * x) / colSums(tau) else fix_mu
    if (ml_step) {
      comp <- function(mu_) {                          # f, f', F, 1 - F at x - mu_j for the current f
        U <- outer(x, mu_, "-")
        if (is.null(f_known)) {
          sym_kde(U, kde$cen, kde$w, kde$h, need_d = TRUE, need_Fb = TRUE)
        } else list(f = f_known$d(U), F = f_known$p(U), Fb = f_known$p(-U),        # f symmetric
                    d = (f_known$d(U + 1e-6) - f_known$d(U - 1e-6)) / 2e-6)
      }
      cache <- new.env()
      eval_th <- function(th) {
        if (!identical(cache$th, th)) { cache$th <- th; cache$r <- rss_plugin_negll(th, comp, rank, H, M, al_new) }
        cache$r
      }
      negll <- function(th) eval_th(th)$v
      negll_gr <- function(th) eval_th(th)$gr
      th0 <- c(log(pi[-1] / pi[1]), mu)
      op <- tryCatch(stats::optim(th0, negll, negll_gr, method = "BFGS", control = list(reltol = 1e-12, maxit = 200)),
                     error = function(e) NULL)
      if (is.null(op) || op$convergence != 0 || !all(is.finite(op$par)) || op$value >= 1e100 ||
          !all(is.finite(negll_gr(op$par)))) { status <- "ml_step_failed"; break }
      p_ <- exp(c(0, op$par[seq_len(M - 1)])); pi_new <- p_ / sum(p_)
      mu_new <- op$par[M - 1 + seq_len(M)]
    }
    if (any(!is.finite(c(pi_new, mu_new)))) { status <- "numerical"; break }
    change <- max(abs(c(pi_new - pi, mu_new - mu)))
    change_al <- if (is.null(al)) 0 else max(abs(al_new - al))
    pi <- pi_new; mu <- mu_new; al <- al_new
    # ---- S-step: update f from the centred data
    if (is.null(f_known)) kde <- make_kde(tau, mu)
    if (!is.null(tr)) tr[it, ] <- c(pi, mu)
    if (algorithm == "deterministic") {
      if (change < control$tol && change_al < 100 * control$tol) { converged <- TRUE; status <- "ok"; break }
    } else if (control$stop_rule == "thesis") {
      if (change < control$eps) { converged <- TRUE; status <- "ok"; break }
    } else if (it > control$burn_in && !is.null(al)) { al_sum <- al_sum + al; n_avg <- n_avg + 1 }
  }

  if (algorithm == "stochastic" && control$stop_rule == "fixed" && status != "numerical") {
    keep <- (control$burn_in + 1):max_it                # average after burn-in (Bordes et al.)
    est <- colMeans(tr[keep, , drop = FALSE])
    pi <- est[seq_len(M)]; mu <- est[M + seq_len(M)]
    if (!is.null(al) && n_avg > 0) al <- al_sum / n_avg
    converged <- TRUE; status <- "ok"
  }
  o <- order(mu)
  list(pi = pi[o], mu = mu[o], alpha = al, bw = if (is.null(kde)) NA_real_ else kde$h,
       iterations = it, converged = converged, status = status,
       separation = if (M > 1) min(diff(mu[o])) else NA_real_,
       tau = tau[, o, drop = FALSE], kde = kde, mean_true_rank = hbar, ml_step = ml_step,
       trace = if (control$trace && !is.null(tr)) tr[seq_len(it), , drop = FALSE] else NULL)
}

#' Density and CDF estimates of f from a fit, on a grid of centred values.
predict_f <- function(fit, u) sym_kde(u, fit$kde$cen, fit$kde$w, fit$kde$h)
