\name{alpha_mstep}
\alias{alpha_mstep}
\title{M-Step for a Doubly Stochastic Misplacement Matrix}
\description{
Maximises \eqn{\sum_{r,h}\Phi_{rh}\log\alpha_{rh}} over doubly stochastic matrices, optionally
also symmetric, by Newton's method on the Lagrange multipliers of the stationarity conditions
\eqn{\alpha_{rh} = \Phi_{rh}/(\lambda_r + \nu_h)}.
}
\usage{
alpha_mstep(Phi, symmetric = TRUE, tol = 1e-10, max_iter = 200)
}
\arguments{
\item{Phi}{an \eqn{H \times H}{H x H} matrix of expected counts, \eqn{\Phi_{rh} = \sum_i \phi_{rh}(x_{[r]i})}.}
\item{symmetric}{impose \eqn{\alpha = \alpha^\top}{alpha = t(alpha)}.}
\item{tol}{tolerance on the row (and column) sums.}
\item{max_iter}{maximum number of Newton steps.}
}
\value{\code{list(alpha, converged, iterations)}.}
\examples{
Phi <- matrix(c(8, 2, 0, 2, 6, 2, 0, 2, 8), 3)
a <- alpha_mstep(Phi)$alpha
rowSums(a); colSums(a)
}
