\name{metrics}
\alias{fit_failed}
\alias{mc_summary}
\alias{paired_mse_ratio}
\title{Failure Flag and Monte Carlo Summaries}
\description{
\code{fit_failed} flags failed fits; \code{mc_summary} gives bias, standard deviation and root mean
squared error with Monte Carlo standard errors; \code{paired_mse_ratio} gives the ratio of mean
squared errors of two methods applied to the same data sets, with a delta-method standard error.
}
\usage{
fit_failed(status, separation, pi_min, sd_x, N, sep_tol = 0.05)
mc_summary(est, truth)
paired_mse_ratio(est_a, est_b, truth)
}
\arguments{
\item{status}{fit status (\code{"ok"} or otherwise).}
\item{separation}{distance between the fitted locations.}
\item{pi_min}{smallest fitted mixing proportion.}
\item{sd_x}{sample standard deviation of the data.}
\item{N}{sample size.}
\item{sep_tol}{merged-location threshold, as a fraction of \code{sd_x}.}
\item{est, est_a, est_b}{vectors of estimates over replicates (paired for \code{paired_mse_ratio}).}
\item{truth}{the true parameter value.}
}
\details{
A fit fails if it did not converge, hit a numerical problem, or is degenerate: locations closer
than \code{sep_tol * sd_x}, or a mixing proportion below \eqn{1/N}. \code{mc_summary} and
\code{paired_mse_ratio} use the finite estimates; failed fits are not removed.
}
\value{
\code{fit_failed}: a logical vector. \code{mc_summary}: named vector \code{n, mean, bias,
bias_se, sd, rmse, rmse_se}. \code{paired_mse_ratio}: named vector \code{n, ratio, se}.
}
\examples{
set.seed(5)
a <- rnorm(1000, 0, 1); b <- a + rnorm(1000, 0, 0.5)
paired_mse_ratio(a, b, 0)
mc_summary(a, 0)
}
