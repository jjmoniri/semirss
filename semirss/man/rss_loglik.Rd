\name{rss_loglik}
\alias{rss_loglik}
\title{Observed-Data Log-Likelihood of a Ranked Set Sample}
\description{
Evaluates the ranked-set log-likelihood under the constant-weight misplacement model,
\eqn{\sum_{i,r}[\log g(x_{[r]i}) + \log\sum_h \alpha_{rh} b_h\{G(x_{[r]i})\}]}, for given
component density and distribution functions.
}
\usage{
rss_loglik(x, rank, H, pi, mu, alpha, dens, cdf)
}
\arguments{
\item{x}{observations.}
\item{rank}{judgment ranks in \code{1:H}.}
\item{H}{set size.}
\item{pi, mu}{mixing proportions and locations.}
\item{alpha}{misplacement matrix.}
\item{dens, cdf}{component density and distribution function, as functions of the centred argument.}
}
\value{A number.}
\examples{
set.seed(4)
e <- error_dist("normal", 0.5)
d <- rmix_rss(10, 3, c(0.4, 0.6), c(0, 2), e)
rss_loglik(d$x, d$rank, 3, c(0.4, 0.6), c(0, 2), diag(3), e$d, e$p)
}
