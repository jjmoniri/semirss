# Test suite in base R (no test framework is installed on this machine).
# Run from the package root:  Rscript --vanilla tests/run_tests.R
# Exits with status 1 if any test fails.
# Under R CMD check the source folder is not available: the installed package's namespace
# (including internal functions) is attached instead.
args <- commandArgs(trailingOnly = FALSE)
here <- sub("^--file=", "", args[grep("^--file=", args)])
root <- if (length(here)) normalizePath(file.path(dirname(here), "..")) else getwd()
if (dir.exists(file.path(root, "R")) && file.exists(file.path(root, "R", "em.R"))) {
  for (f in list.files(file.path(root, "R"), full.names = TRUE)) source(f)
} else {
  ns <- asNamespace("semirss")
  for (nm in ls(ns, all.names = TRUE)) assign(nm, get(nm, envir = ns))
}

n_pass <- 0; n_fail <- 0
test <- function(name, expr) {
  r <- tryCatch({ force(expr); TRUE }, error = function(e) conditionMessage(e))
  if (isTRUE(r)) { n_pass <<- n_pass + 1; cat("PASS ", name, "\n") }
  else { n_fail <<- n_fail + 1; cat("FAIL ", name, " :: ", r, "\n") }
}
near <- function(a, b, tol) stopifnot(all(abs(a - b) <= tol))

## ---------------------------------------------------------------- error distributions
for (nm in c("normal", "t5", "laplace")) local({
  e <- error_dist(nm, 0.5)
  test(paste("error_dist", nm, "density integrates to one, sd as requested, cdf matches"), {
    # integrate each half-line separately: the Laplace density has a kink at zero
    near(2 * integrate(e$d, 0, Inf)$value, 1, 1e-6)
    near(sqrt(2 * integrate(function(u) u^2 * e$d(u), 0, Inf)$value), 0.5, 1e-5)
    for (q in c(-1, -0.2, 0, 0.3, 1.2))
      near(e$p(q), 0.5 + sign(q) * integrate(e$d, 0, abs(q))$value, 1e-6)
    near(e$d(0.7), e$d(-0.7), 1e-12)
  })
  test(paste("error_dist", nm, "sampler has the requested sd"), {
    set.seed(1); near(sd(e$r(2e5)), 0.5, 0.01)
  })
})

## ---------------------------------------------------------------- samplers
pi0 <- c(0.4, 0.6); mu0 <- c(0, 3); e0 <- error_dist("normal", 0.5)
test("mixture_sd matches the thesis setting (1.552)", near(mixture_sd(pi0, mu0, 0.5), sqrt(2.41), 1e-12))
test("Dell-Clutter noise delivers the labelled correlation (population_sd)", {
  for (rho in c(0.9, 0.75, 0.5)) {
    tau <- dell_clutter_tau(rho, pi0, mu0, 0.5)
    near(mixture_sd(pi0, mu0, 0.5) / sqrt(2.41 + tau^2), rho, 1e-12)
    set.seed(2); d <- rmix_srs(2e5, pi0, mu0, e0); u <- d$x + tau * rnorm(2e5)
    near(cor(d$x, u), rho, 0.01)
  }
})
test("legacy component_sd scaling delivers 0.873 for nominal 0.5 (documents finding F5)", {
  tau <- dell_clutter_tau(0.5, pi0, mu0, 0.5, "component_sd")
  near(sqrt(2.41 / (2.41 + tau^2)), 0.873, 0.001)
})
test("rmix_rss is balanced and, under perfect ranking, judgment rank = true rank", {
  set.seed(3); d <- rmix_rss(30, 3, pi0, mu0, e0, rho = 1)
  stopifnot(nrow(d) == 90, all(table(d$rank) == 30), all(d$rank == d$true_rank))
})
test("rmix_rss: pooled balanced sample has the mixture as marginal (mean and component share)", {
  set.seed(4); d <- rmix_rss(20000, 3, pi0, mu0, e0, rho = 0.7)
  near(mean(d$z == 1), 0.4, 0.01); near(mean(d$x), 1.8, 0.03)
  stopifnot(mean(d$rank == d$true_rank) < 0.95)
})
test("true_alpha is doubly stochastic, symmetric, identity under perfect ranking", {
  set.seed(5); a <- true_alpha(3, pi0, mu0, e0, rho = 0.6, nsets = 5e4)
  near(rowSums(a), 1, 1e-10); near(colSums(a), 1, 1e-10); near(a, t(a), 1e-12)
  stopifnot(all(diag(a) < 1), identical(true_alpha(3, pi0, mu0, e0, rho = 1), diag(3)))
})
test("empirical misplacement frequencies of rmix_rss agree with true_alpha", {
  set.seed(6); a <- true_alpha(3, pi0, mu0, e0, rho = 0.6, nsets = 2e5)
  d <- rmix_rss(40000, 3, pi0, mu0, e0, rho = 0.6)
  emp <- unclass(table(d$rank, d$true_rank)) / 40000
  near(emp, a, 0.01)
})

test("rmix_rss_bw: balanced, misplacement frequencies match A, marginal is the mixture", {
  A <- matrix(c(0.7, 0.2, 0.1, 0.2, 0.6, 0.2, 0.1, 0.2, 0.7), 3, 3)
  set.seed(5); d <- rmix_rss_bw(40000, 3, pi0, mu0, e0, A)
  stopifnot(all(table(d$rank) == 40000))
  emp <- unclass(table(d$rank, d$true_rank)) / 40000; dimnames(emp) <- NULL
  near(emp, A, 0.01)
  near(mean(d$x), sum(pi0 * mu0), 0.02); near(mean(d$z == 1), pi0[1], 0.01)
  ord <- vapply(split(d$x, d$true_rank), mean, 0); stopifnot(all(diff(ord) > 0))
})

## ---------------------------------------------------------------- kernel estimate
test("sym_kde: density integrates to one, is symmetric; F is its integral, monotone, F(0)=1/2", {
  set.seed(7); cen <- rnorm(40, 0.3, 1); w <- runif(40); w <- w / sum(w); h <- 0.35
  f <- function(u) sym_kde(u, cen, w, h)$f
  near(integrate(f, -Inf, Inf)$value, 1, 1e-6)
  u <- seq(-4, 4, length.out = 201); k <- sym_kde(u, cen, w, h)
  near(k$f, rev(k$f), 1e-12); near(k$F + rev(k$F), 1, 1e-12)
  stopifnot(all(diff(k$F) > 0), all(k$F > 0), all(k$F < 1)); near(sym_kde(0, cen, w, h)$F, 0.5, 1e-12)
  for (q in c(-1.5, 0.4, 2)) near(sym_kde(q, cen, w, h)$F, integrate(f, -Inf, q)$value, 1e-6)
})
test("sym_kde: derivative and upper tail are correct", {
  set.seed(18); cen <- rnorm(30); w <- rep(1 / 30, 30); u <- seq(-3, 3, length.out = 41)
  k <- sym_kde(u, cen, w, 0.4, need_d = TRUE, need_Fb = TRUE)
  nd <- (sym_kde(u + 1e-6, cen, w, 0.4)$f - sym_kde(u - 1e-6, cen, w, 0.4)$f) / 2e-6
  near(k$d, nd, 1e-6); near(k$F + k$Fb, 1, 1e-12); near(k$Fb, rev(k$F), 1e-12)
})
test("sym_kde keeps the shape of a matrix argument", {
  U <- matrix(seq(-1, 1, length.out = 6), 3, 2); k <- sym_kde(U, c(-0.2, 0.5), c(0.5, 0.5), 0.3)
  stopifnot(identical(dim(k$f), dim(U)), identical(dim(k$F), dim(U)))
})
test("bandwidth rules return positive numbers; 'formula' equals (4/(3N))^(1/5)", {
  set.seed(8); x <- rnorm(90)
  near(bandwidth("formula", x), (4 / 270)^(1 / 5), 1e-12); near(bandwidth("pooled", x), bw.nrd0(x), 1e-12)
  stopifnot(bandwidth("centred", x, resid = x, w = rep(1, 90)) > 0, bandwidth(0.3, x) == 0.3)
})

## ---------------------------------------------------------------- alpha M-step
test("alpha_mstep returns a doubly stochastic matrix (symmetric and general)", {
  set.seed(9)
  for (H in c(2, 3, 5)) for (k in 1:20) {
    Phi <- matrix(rexp(H * H), H, H) + diag(3, H); Phi <- 30 * Phi / rowSums(Phi)
    for (sym in c(TRUE, FALSE)) {
      r <- alpha_mstep(Phi, symmetric = sym); a <- r$alpha
      stopifnot(r$converged, all(a > 0)); near(rowSums(a), 1, 1e-7); near(colSums(a), 1, 1e-7)
      if (sym) near(a, t(a), 1e-12)
    }
  }
})
test("alpha_mstep recovers alpha when the expected counts are n * alpha", {
  A <- matrix(c(.7, .2, .1, .2, .6, .2, .1, .2, .7), 3, 3)
  near(alpha_mstep(30 * A, TRUE)$alpha, A, 1e-7); near(alpha_mstep(30 * A, FALSE)$alpha, A, 1e-7)
})
test("alpha_mstep maximises the objective over feasible symmetric perturbations", {
  set.seed(10); H <- 4
  Phi <- matrix(rexp(H * H), H, H) + diag(2, H); Phi <- 25 * Phi / rowSums(Phi)
  a <- alpha_mstep(Phi, TRUE)$alpha; obj <- function(m) sum(Phi * log(m))
  for (k in 1:200) {
    i <- sample(H, 2); d <- matrix(0, H, H); eps <- runif(1, -0.01, 0.01)
    d[i[1], i[1]] <- eps; d[i[2], i[2]] <- eps; d[i[1], i[2]] <- -eps; d[i[2], i[1]] <- -eps
    b <- a + d; if (all(b > 0)) stopifnot(obj(b) <= obj(a) + 1e-9)
  }
})

## ---------------------------------------------------------------- estimator
set.seed(11); rss <- rmix_rss(30, 3, pi0, mu0, e0, rho = 0.8); srs <- rmix_srs(90, pi0, mu0, e0)
test("init_values does not depend on the order of the data", {
  a <- init_values(rss$x); b <- init_values(rev(rss$x)); near(unlist(a), unlist(b), 1e-12)
})
test("SRS fit converges, proportions sum to one, locations ordered", {
  f <- fit_semimix(srs$x); stopifnot(f$status == "ok", f$mu[1] < f$mu[2]); near(sum(f$pi), 1, 1e-12)
})
test("row-order invariance: permuting the rows leaves every estimate unchanged (srs and rank)", {
  o <- sample(90)
  for (pu in c("srs", "rank")) {
    a <- fit_semimix(rss$x, rss$rank, 3, pi_update = pu)
    b <- fit_semimix(rss$x[o], rss$rank[o], 3, pi_update = pu)
    near(c(a$pi, a$mu), c(b$pi, b$mu), 1e-8)
    if (pu == "rank") near(a$alpha, b$alpha, 1e-6)
    stopifnot(a$status == "ok")
  }
})
test("rank information: permuting the ranks changes the rank-aware fit and not the srs fit", {
  set.seed(12); pr <- sample(rss$rank)
  a <- fit_semimix(rss$x, rss$rank, 3, pi_update = "rank"); b <- fit_semimix(rss$x, pr, 3, pi_update = "rank")
  stopifnot(abs(a$pi[1] - b$pi[1]) > 1e-4)
  c1 <- fit_semimix(rss$x, rss$rank, 3, pi_update = "srs"); c2 <- fit_semimix(rss$x, pr, 3, pi_update = "srs")
  near(c(c1$pi, c1$mu), c(c2$pi, c2$mu), 1e-12)
})
test("estimated alpha is doubly stochastic and symmetric", {
  a <- fit_semimix(rss$x, rss$rank, 3, pi_update = "rank")$alpha
  near(rowSums(a), 1, 1e-6); near(colSums(a), 1, 1e-6); near(a, t(a), 1e-10)
})
test("known f, fixed mu and alpha: the eq. (3.51) update climbs the RSS likelihood to its maximiser", {
  A <- true_alpha(3, pi0, mu0, e0, rho = 0.8, nsets = 5e4)
  ll <- function(p) rss_loglik(rss$x, rss$rank, 3, c(p, 1 - p), mu0, A, e0$d, e0$p)
  path <- vapply(1:25, function(k) {
    f <- fit_semimix(rss$x, rss$rank, 3, pi_update = "rank", alpha = "fixed", alpha0 = A,
                     f_known = e0, fix_mu = mu0, control = fit_control(max_iter = k, tol = 0))
    ll(f$pi[1]) }, 0)
  stopifnot(all(diff(path) >= -1e-9))
  f <- fit_semimix(rss$x, rss$rank, 3, pi_update = "rank", alpha = "fixed", alpha0 = A,
                   f_known = e0, fix_mu = mu0, control = fit_control(tol = 1e-10, max_iter = 5000))
  near(f$pi[1], optimize(ll, c(0.01, 0.99), maximum = TRUE, tol = 1e-10)$maximum, 1e-5)
})
test("known f, fixed mu, alpha estimated: the observed RSS likelihood never decreases", {
  path <- vapply(1:30, function(k) {
    f <- fit_semimix(rss$x, rss$rank, 3, pi_update = "rank", alpha = "estimate", alpha_symmetric = TRUE,
                     f_known = e0, fix_mu = mu0, control = fit_control(max_iter = k, tol = 0))
    rss_loglik(rss$x, rss$rank, 3, f$pi, mu0, f$alpha, e0$d, e0$p) }, 0)
  stopifnot(all(diff(path) >= -1e-8))
})
test("ml_step with known f and fixed alpha reproduces the parametric RSS maximum likelihood estimate", {
  A <- true_alpha(3, pi0, mu0, e0, rho = 0.8, nsets = 5e4)
  f <- fit_semimix(rss$x, rss$rank, 3, pi_update = "rank", alpha = "fixed", alpha0 = A,
                   f_known = e0, ml_step = TRUE, control = fit_control(tol = 1e-9))
  nll <- function(th) -rss_loglik(rss$x, rss$rank, 3, c(plogis(th[1]), 1 - plogis(th[1])), th[2:3], A, e0$d, e0$p)
  o <- optim(c(qlogis(0.4), 0, 3), nll, method = "BFGS", control = list(reltol = 1e-14))
  stopifnot(f$status == "ok"); near(c(f$pi[1], f$mu), c(plogis(o$par[1]), o$par[2:3]), 1e-5)
})
test("rss_plugin_negll: analytic gradient matches finite differences (M = 2 and 3)", {
  set.seed(19)
  for (M in 2:3) {
    mu_ <- c(0, 3, 6)[1:M]; d <- rmix_rss(20, 4, rep(1 / M, M), mu_, e0, rho = 0.8)
    cen <- rnorm(80, 0, 0.5); w <- rep(1 / 80, 80)
    comp <- function(m) sym_kde(outer(d$x, m, "-"), cen, w, 0.3, need_d = TRUE, need_Fb = TRUE)
    A <- true_alpha(4, rep(1 / M, M), mu_, e0, 0.8, nsets = 2e4)
    th <- c(rnorm(M - 1, 0, 0.3), mu_ + rnorm(M, 0, 0.1))
    r <- rss_plugin_negll(th, comp, d$rank, 4, M, A)
    ng <- vapply(seq_along(th), function(k) { a <- th; b <- th; a[k] <- a[k] + 1e-6; b[k] <- b[k] - 1e-6
      (rss_plugin_negll(a, comp, d$rank, 4, M, A)$v - rss_plugin_negll(b, comp, d$rank, 4, M, A)$v) / 2e-6 }, 0)
    near(r$gr, ng, 1e-4 * max(1, abs(ng)))
  }
})
test("rss_ll_from agrees with rss_loglik", {
  A <- matrix(c(.7, .2, .1, .2, .6, .2, .1, .2, .7), 3, 3); U <- outer(rss$x, mu0, "-")
  near(rss_ll_from(e0$d(U), e0$p(U), e0$p(-U), pi0, rss$rank, 3, A),
       rss_loglik(rss$x, rss$rank, 3, pi0, mu0, A, e0$d, e0$p), 1e-8)
})
test("ml_step: row-order invariant; permuting the ranks changes the locations", {
  o <- sample(90); set.seed(21); pr <- sample(rss$rank)
  a <- fit_semimix(rss$x, rss$rank, 3, pi_update = "rank", ml_step = TRUE)
  b <- fit_semimix(rss$x[o], rss$rank[o], 3, pi_update = "rank", ml_step = TRUE)
  c3 <- fit_semimix(rss$x, pr, 3, pi_update = "rank", ml_step = TRUE)
  stopifnot(a$status == "ok"); near(c(a$pi, a$mu), c(b$pi, b$mu), 1e-6)
  stopifnot(max(abs(a$mu - c3$mu)) > 1e-4)
})
test("ml_step with uniform alpha ignores the ranks (the no-rank control for the likelihood update)", {
  U3 <- matrix(1 / 3, 3, 3); set.seed(22); pr <- sample(rss$rank)
  a <- fit_semimix(rss$x, rss$rank, 3, pi_update = "rank", alpha = "fixed", alpha0 = U3, ml_step = TRUE)
  b <- fit_semimix(rss$x, pr, 3, pi_update = "rank", alpha = "fixed", alpha0 = U3, ml_step = TRUE)
  stopifnot(a$status == "ok"); near(c(a$pi, a$mu), c(b$pi, b$mu), 1e-8)
  # with known f the uniform-alpha RSS likelihood is the i.i.d. likelihood: same estimate as the i.i.d. MLE
  k <- fit_semimix(rss$x, rss$rank, 3, pi_update = "rank", alpha = "fixed", alpha0 = U3, f_known = e0,
                   ml_step = TRUE, control = fit_control(tol = 1e-9))
  nll <- function(th) -sum(log(plogis(th[1]) * e0$d(rss$x - th[2]) + (1 - plogis(th[1])) * e0$d(rss$x - th[3])))
  o <- optim(c(qlogis(.4), 0, 3), nll, method = "BFGS", control = list(reltol = 1e-14))
  near(c(k$pi[1], k$mu), c(plogis(o$par[1]), o$par[2:3]), 1e-5)
})
test("perfect ranking with alpha fixed at identity runs and uses the ranks as true ranks", {
  set.seed(13); d <- rmix_rss(30, 3, pi0, mu0, e0, rho = 1)
  f <- fit_semimix(d$x, d$rank, 3, pi_update = "rank", alpha = "fixed", alpha0 = diag(3))
  stopifnot(f$status == "ok"); near(f$mean_true_rank, d$rank, 1e-12)
})
test("larger-sample sanity: SRS and rank-aware fits are close to the truth at N = 600", {
  set.seed(14); s <- rmix_srs(600, pi0, mu0, e0); r <- rmix_rss(200, 3, pi0, mu0, e0, rho = 0.8)
  a <- fit_semimix(s$x); b <- fit_semimix(r$x, r$rank, 3, pi_update = "rank")
  near(a$pi[1], 0.4, 0.06); near(a$mu, mu0, 0.12); near(b$pi[1], 0.4, 0.06); near(b$mu, mu0, 0.12)
})
test("stochastic algorithm: fixed-length run with averaging, and the thesis stopping rule", {
  set.seed(15)
  a <- fit_semimix(rss$x, rss$rank, 3, pi_update = "rank", algorithm = "stochastic",
                   control = fit_control(n_iter = 120, burn_in = 40))
  b <- fit_semimix(srs$x, algorithm = "stochastic", bandwidth = "pooled",
                   control = fit_control(stop_rule = "thesis", max_iter = 2000))
  stopifnot(a$status == "ok", a$iterations == 120, b$status == "ok", b$iterations < 2000)
  near(sum(a$pi), 1, 1e-10); near(rowSums(a$alpha), 1, 1e-6)
})
test("three components run (M = 3)", {
  set.seed(16); d <- rmix_rss(60, 3, c(.3, .4, .3), c(0, 3, 6), e0, rho = 0.9)
  f <- fit_semimix(d$x, d$rank, 3, M = 3, pi_update = "rank")
  stopifnot(f$status == "ok", length(f$pi) == 3); near(sum(f$pi), 1, 1e-10); near(f$mu, c(0, 3, 6), 0.5)
})

## ---------------------------------------------------------------- information
test("asymptotic_variances: uniform alpha makes rank, ignore and SRS coincide; ranks help at alpha = I", {
  v <- asymptotic_variances(0.4, c(0, 1.5), 0.5, 3, matrix(1 / 3, 3, 3), grid = 4001)
  near(v["rank", ], v["srs", ], 1e-6 * max(v)); near(v["ignore", ], v["srs", ], 1e-6 * max(v))
  w <- asymptotic_variances(0.4, c(0, 1.5), 0.5, 3, diag(3), grid = 4001)
  stopifnot(all(w["rank", ] < w["ignore", ]), all(w["ignore", ] < w["srs", ]))
})

## ---------------------------------------------------------------- metrics
test("mc_summary and paired_mse_ratio", {
  set.seed(17); a <- rnorm(4000, 0.1, 1); b <- a + rnorm(4000, 0, 1)
  s <- mc_summary(a, 0); near(s["bias"], 0.1, 0.05); near(s["rmse"]^2, s["bias"]^2 + s["sd"]^2 * 3999 / 4000, 1e-10)
  r <- paired_mse_ratio(a, b, 0); near(r["ratio"], 1.01 / 2.01, 0.05)
  stopifnot(fit_failed("ok", 0.01, 0.4, 1, 90), !fit_failed("ok", 1, 0.4, 1, 90), fit_failed("max_iter", 1, 0.4, 1, 90))
})

cat(sprintf("\n%d passed, %d failed\n", n_pass, n_fail))
if (n_fail > 0) quit(status = 1)
