\name{sym_kde}
\alias{sym_kde}
\alias{bandwidth}
\alias{predict_f}
\title{Symmetrised Kernel Estimate of the Component Density}
\description{
\code{sym_kde} evaluates the symmetrised weighted Gaussian kernel estimate of \eqn{f}, its exact
integral \eqn{F}, and optionally \eqn{f'} and \eqn{1 - F}. \code{bandwidth} implements the
bandwidth rules. \code{predict_f} evaluates the estimate stored in a fitted object.
}
\usage{
sym_kde(u, centres, w, h, need_F = TRUE, need_d = FALSE, need_Fb = FALSE)
bandwidth(rule, x, resid = NULL, w = NULL)
predict_f(fit, u)
}
\arguments{
\item{u}{evaluation points (any shape; the shape is kept).}
\item{centres}{kernel centres \eqn{c_k} (centred observations).}
\item{w}{weights summing to one (for \code{bandwidth}, weights of \code{resid}).}
\item{h}{bandwidth.}
\item{need_F, need_d, need_Fb}{whether to compute \eqn{F}, \eqn{f'} and \eqn{1-F}.}
\item{rule}{\code{"centred"} (Silverman's rule of thumb on the weighted, symmetrised centred residuals; used in the manuscript), \code{"pooled"} (\code{stats::bw.nrd0} on the raw pooled data), \code{"formula"} (\eqn{(4/(3N))^{1/5}}), or a number used as given.}
\item{x}{the data.}
\item{resid}{centred residuals \eqn{x_k - \mu_j} (for \code{"centred"}).}
\item{fit}{an object returned by \code{\link{fit_semimix}}.}
}
\details{
\eqn{\hat f(u) = \frac12\sum_k w_k\{K_h(u - c_k) + K_h(u + c_k)\}}; \eqn{F} is its exact integral,
a proper distribution function with \eqn{F(0) = 1/2}. The centred rule is
\eqn{0.9\min(s, \mathrm{IQR}/1.34)N^{-1/5}} computed from the weighted, symmetrised residuals.
}
\value{
\code{sym_kde}: \code{list(f, F, d, Fb)} with the shape of \code{u} (\code{NULL} for quantities not requested).
\code{bandwidth}: a number. \code{predict_f}: as \code{sym_kde}.
}
\examples{
set.seed(2)
r <- rnorm(200)
w <- rep(1 / 200, 200)
h <- bandwidth("centred", r, resid = r, w = w)
k <- sym_kde(c(-1, 0, 1), r, w, h)
k$F                      # symmetric about 0.5
}
