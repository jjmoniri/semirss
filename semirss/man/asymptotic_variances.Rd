\name{asymptotic_variances}
\alias{asymptotic_variances}
\title{Asymptotic Variances with Known Component Law and Misplacement Matrix}
\description{
Per-measured-unit asymptotic variances of \eqn{(\hat\pi_1, \hat\mu_1, \hat\mu_2)} for a
two-component normal location mixture with known \eqn{\sigma} under balanced RSS: the full
ranked-set likelihood, the rank-ignoring likelihood on the same RSS (sandwich variance), and the
likelihood on an SRS. Used for Table 2 of the manuscript.
}
\usage{
asymptotic_variances(pi1, mu, sigma, H, A, grid = 8001)
}
\arguments{
\item{pi1}{mixing proportion of the first component.}
\item{mu}{the two locations.}
\item{sigma}{common component standard deviation (known).}
\item{H}{set size.}
\item{A}{misplacement matrix assumed by the constant-weight model.}
\item{grid}{number of grid points for the numerical integration.}
}
\value{A \eqn{3 \times 3}{3 x 3} matrix with rows \code{rank}, \code{ignore}, \code{srs} and columns \code{pi1}, \code{mu1}, \code{mu2}.}
\examples{
v <- asymptotic_variances(0.4, c(0, 3), 0.5, H = 3, A = diag(3), grid = 2001)
v["rank", ] / v["ignore", ]
}
