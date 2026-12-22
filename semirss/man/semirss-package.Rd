\name{semirss-package}
\alias{semirss-package}
\alias{semirss}
\docType{package}
\title{Semi-Parametric Location Mixtures from Ranked Set Samples}
\description{
Estimation of two-component (or \eqn{M}-component) location mixtures of a symmetric density,
\deqn{g(x) = \sum_j \pi_j f(x - \mu_j),}{g(x) = sum_j pi_j f(x - mu_j),}
with \eqn{f} unknown, from simple random samples and from balanced ranked set samples with
perfect or imperfect ranking. The package contains the samplers, the kernel estimate of \eqn{f},
the misplacement-matrix M-step, one fitting routine \code{\link{fit_semimix}} whose switches
select every estimator compared in the accompanying manuscript, Monte Carlo summaries, and the
asymptotic benchmark of the manuscript's Section 4.
}
\details{
Estimators used in the manuscript, as calls to \code{\link{fit_semimix}}:
\tabular{ll}{
RI-WM \tab \code{fit_semimix(x)} (rank-ignoring, weighted-mean location update)\cr
RI-L \tab \code{fit_semimix(x, rank, H, pi_update = "rank", ml_step = TRUE, alpha = "fixed", alpha0 = matrix(1/H, H, H))}\cr
CDA(\eqn{\hat\alpha}) \tab \code{fit_semimix(x, rank, H, pi_update = "rank")}\cr
CDA(\eqn{I}) \tab \code{fit_semimix(x, rank, H, pi_update = "rank", alpha = "fixed", alpha0 = diag(H))}\cr
P-RI, P-RA \tab as RI-L with \code{f_known} and \code{alpha0} the uniform or the true matrix\cr
}
The simulation, summary, analysis and figure scripts are in \code{inst/sim}; see the README and
REPRODUCIBILITY.md in the project folder for the full workflow.
}
\author{Seyed Jalaleddin Moniri \email{jjmoniri@gmail.com}}
\keyword{package}
