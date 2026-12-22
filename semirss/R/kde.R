# Symmetrised Gaussian kernel estimate of the component density f and its exact integral F.

#' Evaluate the symmetrised weighted kernel density and its CDF.
#'   f(u) = (1/2) sum_k w_k [K_h(u - c_k) + K_h(u + c_k)],  F(u) = integral of f up to u.
#' F is the exact integral of f (not a running sum of density values), so it is a proper CDF:
#' monotone, in (0, 1), with F(0) = 1/2.
#' @param u evaluation points (any shape; shape is kept).
#' @param centres kernel centres c_k; @param w weights summing to one; @param h bandwidth.
#' @param need_F compute the CDF as well (the rank-ignoring fit does not need it).
#' @param need_d also return the derivative f'(u).
#' @param need_Fb also return 1 - F(u), computed directly (no cancellation in the upper tail).
#' @return list(f, F, d, Fb) with the shape of u (NULL entries when not requested).
sym_kde <- function(u, centres, w, h, need_F = TRUE, need_d = FALSE, need_Fb = FALSE) {
  d <- dim(u); uu <- as.vector(u)
  keep <- w > 0
  cc <- centres[keep]; ww <- w[keep]
  a <- outer(uu, cc, "-") / h
  b <- outer(uu, cc, "+") / h
  # exp() directly: much faster than dnorm() on large arrays, same values
  ea <- exp(-0.5 * a * a); eb <- exp(-0.5 * b * b)
  f <- as.vector((ea + eb) %*% ww) / (2 * h * sqrt(2 * pi))
  Fv <- if (need_F) as.vector((stats::pnorm(a) + stats::pnorm(b)) %*% ww) / 2 else NULL
  dv <- if (need_d) -as.vector((a * ea + b * eb) %*% ww) / (2 * h * h * sqrt(2 * pi)) else NULL
  Fb <- if (need_Fb) as.vector((stats::pnorm(-a) + stats::pnorm(-b)) %*% ww) / 2 else NULL
  if (!is.null(d)) { dim(f) <- d; if (need_F) dim(Fv) <- d; if (need_d) dim(dv) <- d; if (need_Fb) dim(Fb) <- d }
  list(f = f, F = Fv, d = dv, Fb = Fb)
}

weighted_quantile <- function(x, w, probs) {
  o <- order(x); x <- x[o]; w <- w[o] / sum(w)
  cw <- cumsum(w) - w / 2
  stats::approx(cw, x, xout = probs, rule = 2, ties = "ordered")$y
}

#' Bandwidth rules.
#'  "centred": Silverman's rule (as in stats::bw.nrd0) on the centred residuals x_i - mu_j
#'             weighted by the posterior probabilities; recomputed at every iteration.
#'  "pooled":  stats::bw.nrd0 on the raw pooled data (what the thesis code and the mixtools
#'             default do; includes the between-component spread).
#'  "formula": (4 / (3 N))^(1/5), the value stated in the thesis text (assumes unit-variance f).
#'  numeric:   used as given.
bandwidth <- function(rule, x, resid = NULL, w = NULL) {
  if (is.numeric(rule)) return(rule)
  N <- length(x)
  switch(rule,
    pooled = stats::bw.nrd0(x),
    formula = (4 / (3 * N))^(1 / 5),
    centred = {
      r <- c(resid, -resid); ww <- c(w, w) / (2 * sum(w))
      s <- sqrt(sum(ww * r^2))
      q <- weighted_quantile(r, ww, c(0.25, 0.75))
      lo <- min(s, (q[2] - q[1]) / 1.34)
      if (!is.finite(lo) || lo <= 0) lo <- s
      0.9 * lo * N^(-1 / 5)
    },
    stop("unknown bandwidth rule: ", rule))
}
