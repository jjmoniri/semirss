\name{samplers}
\alias{rmix_srs}
\alias{rmix_rss}
\alias{rmix_rss_bw}
\alias{dell_clutter_tau}
\alias{true_alpha}
\title{Simple Random and Ranked Set Samples from a Location Mixture}
\description{
Draw a simple random sample, or a balanced ranked set sample with concomitant (Dell--Clutter)
ranking or with ranking errors generated from the constant-weight misplacement model; compute
the concomitant noise level for a target correlation, and the misplacement matrix implied by
concomitant ranking.
}
\usage{
rmix_srs(n, pi, mu, err)
rmix_rss(n, H, pi, mu, err, rho = 1, noise_scale = "population_sd")
rmix_rss_bw(n, H, pi, mu, err, A)
dell_clutter_tau(rho, pi, mu, sigma, scale = c("population_sd", "component_sd"))
true_alpha(H, pi, mu, err, rho, noise_scale = "population_sd", nsets = 2e5)
}
\arguments{
\item{n}{for \code{rmix_srs}, the sample size; otherwise the number of cycles.}
\item{H}{set size.}
\item{pi, mu}{mixing proportions and locations.}
\item{err}{component law, as returned by \code{\link{error_dist}}.}
\item{rho}{correlation between the response and the ranking concomitant, in (0, 1]; \code{rho = 1} gives perfect ranking.}
\item{noise_scale, scale}{whether the concomitant noise is scaled by the standard deviation of the mixture (\code{"population_sd"}, used throughout the manuscript) or of a component (\code{"component_sd"}).}
\item{A}{an \eqn{H \times H}{H x H} doubly stochastic misplacement matrix: \code{A[r, h]} is the probability that the unit given judgment rank \eqn{r} is the \eqn{h}-th smallest of its set.}
\item{sigma}{component standard deviation.}
\item{nsets}{number of simulated sets for the Monte Carlo estimate.}
}
\details{
In \code{rmix_rss}, each of the \eqn{nH} sets holds \eqn{H} independent draws; units are ranked on
\eqn{U = X + \tau\varepsilon} with \eqn{\varepsilon \sim N(0,1)} and \eqn{\tau} from
\code{dell_clutter_tau}, so that \eqn{\mathrm{corr}(X, U) = \rho}{corr(X, U) = rho}, and the unit with judgment rank
\eqn{r} is measured in the \eqn{r}-th set of each cycle.
In \code{rmix_rss_bw} the true rank \eqn{h} of the unit measured for judgment rank \eqn{r} is drawn
from row \eqn{r} of \code{A}, and the unit is the \eqn{h}-th order statistic of a fresh set; under
this model the constant-weight rank-aware likelihood is correctly specified.
\code{true_alpha} returns the symmetrised matrix of misplacement frequencies in \code{nsets}
simulated sets (the identity when \code{rho >= 1}).
}
\value{
\code{rmix_srs}: \code{data.frame(x, z)}, with \code{z} the component label.
\code{rmix_rss}, \code{rmix_rss_bw}: \code{data.frame(x, rank, z, true_rank, cycle)}.
\code{dell_clutter_tau}: the noise standard deviation \eqn{\tau}.
\code{true_alpha}: an \eqn{H \times H}{H x H} matrix.
}
\examples{
set.seed(1)
e <- error_dist("normal", 0.5)
d <- rmix_rss(n = 18, H = 5, pi = c(0.4, 0.6), mu = c(0, 2), err = e, rho = 0.9)
table(judged = d$rank, true = d$true_rank)
A <- true_alpha(5, c(0.4, 0.6), c(0, 2), e, rho = 0.9, nsets = 2e4)
round(A, 2)
}
