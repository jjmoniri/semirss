\name{fit_semimix}
\alias{fit_semimix}
\alias{fit_control}
\alias{init_values}
\title{Fit a Semi-Parametric Symmetric Location Mixture}
\description{
EM-type estimation of \eqn{g(x) = \sum_j \pi_j f(x - \mu_j)} with \eqn{f} symmetric and unknown,
from a simple random sample or a balanced ranked set sample. One routine serves every estimator
compared in the manuscript; the estimators differ only in the documented switches.
}
\usage{
fit_semimix(x, rank = NULL, H = NULL, M = 2, pi_update = c("srs", "rank"),
            alpha = c("estimate", "fixed"), alpha0 = NULL, alpha_symmetric = TRUE,
            algorithm = c("deterministic", "stochastic"), bandwidth = "centred",
            f_known = NULL, fix_mu = NULL, init = NULL, control = fit_control(),
            ml_step = FALSE)
fit_control(tol = 1e-6, max_iter = 1000, n_iter = 300, burn_in = 100,
            stop_rule = c("fixed", "thesis"), eps = 1e-3, alpha_start_diag = 0.6,
            trace = FALSE, alpha_inner = NULL)
init_values(x, M = 2)
}
\arguments{
\item{x}{observations.}
\item{rank}{judgment ranks in \code{1:H}; \code{NULL} for a simple random sample.}
\item{H}{set size (required with \code{rank}).}
\item{M}{number of components.}
\item{pi_update}{\code{"srs"}: \eqn{\pi_j} is the mean posterior probability (ranks ignored); \code{"rank"}: the rank-aware update with normalising constant \eqn{nH^2} (manuscript equation 4).}
\item{alpha}{\code{"estimate"} the misplacement matrix by \code{\link{alpha_mstep}}, or keep it \code{"fixed"} at \code{alpha0}.}
\item{alpha0}{starting or fixed misplacement matrix; default diagonal \code{alpha_start_diag} with equal off-diagonal entries.}
\item{alpha_symmetric}{impose symmetry on the estimated matrix.}
\item{algorithm}{\code{"deterministic"}: posterior-weighted kernel step, iterated to convergence; \code{"stochastic"}: component labels drawn at each iteration, with averaging after burn-in (\code{stop_rule = "fixed"}) or the thesis stopping rule.}
\item{bandwidth}{bandwidth rule; see \code{\link{bandwidth}}.}
\item{f_known}{optional \code{list(d, p)}: a known component density and distribution function (parametric benchmarks).}
\item{fix_mu}{optional vector of fixed locations (testing).}
\item{init}{optional \code{list(pi, mu, sigma)} of starting values; default \code{init_values(x, M)}.}
\item{control}{a list from \code{fit_control}.}
\item{ml_step}{with \code{pi_update = "rank"}: update \eqn{(\pi, \mu)} by maximising the observed ranked-set log-likelihood with the current kernel estimate and \code{alpha} held fixed (BFGS, analytic gradient). With \code{alpha} fixed at the uniform matrix \code{matrix(1/H, H, H)} the ranks drop out and this is the rank-ignoring likelihood-type update RI-L.}
\item{tol}{convergence tolerance on the largest change in \eqn{(\pi, \mu)} (deterministic algorithm); the tolerance for \eqn{\alpha} is \code{100 * tol}.}
\item{max_iter}{iteration cap (deterministic algorithm).}
\item{n_iter, burn_in}{run length and burn-in of the stochastic algorithm with averaging.}
\item{stop_rule, eps}{stopping rule of the stochastic algorithm and its tolerance.}
\item{alpha_start_diag}{diagonal of the default starting misplacement matrix.}
\item{trace}{store the path of \eqn{(\pi, \mu)}.}
\item{alpha_inner}{number of \eqn{\alpha} M-steps per outer iteration; \code{NULL} means 1, or 500 with \code{ml_step}.}
}
\details{
Starting values (\code{init_values}): one-dimensional \eqn{k}-means started from the quantiles
\eqn{(2j-1)/(2M)}; the first kernel estimate uses posterior weights under a normal working model.
A fit's \code{status} is \code{"ok"}, \code{"max_iter"}, \code{"numerical"} or
\code{"ml_step_failed"}; estimates are always returned so that failures can be counted rather
than dropped (see \code{\link{fit_failed}}).
}
\value{
A list with elements \code{pi}, \code{mu} (ordered by location), \code{alpha}, \code{bw},
\code{iterations}, \code{converged}, \code{status}, \code{separation} (smallest distance
between fitted locations), \code{tau} (posterior probabilities), \code{kde} (the final kernel
estimate), \code{mean_true_rank} (posterior mean true rank of each unit, rank-aware update
only), \code{ml_step} and \code{trace}.
}
\references{
The rank-aware algorithm follows the latent-variable construction of Hatefi, Jafari Jozani and
Ziou (2014, Statistica Sinica 24, 675--698) and Hatefi, Jafari Jozani and Ozturk (2015,
Scandinavian Journal of Statistics 42, 848--871), as extended to semi-parametric components in
the author's MSc thesis (Memorial University of Newfoundland, 2021).
}
\examples{
set.seed(3)
e <- error_dist("normal", 0.5)
d <- rmix_rss(n = 18, H = 5, pi = c(0.4, 0.6), mu = c(0, 2), err = e, rho = 0.9)
f1 <- fit_semimix(d$x)                                         # RI-WM
f2 <- fit_semimix(d$x, rank = d$rank, H = 5, pi_update = "rank")  # CDA(alpha-hat)
rbind(RI_WM = c(f1$pi[1], f1$mu), CDA = c(f2$pi[1], f2$mu))
}
