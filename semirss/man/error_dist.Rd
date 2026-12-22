\name{error_dist}
\alias{error_dist}
\alias{mixture_sd}
\title{Component Laws and Mixture Standard Deviation}
\description{
\code{error_dist} returns a symmetric, zero-mean component law scaled to standard deviation
\code{sigma}: normal, Student \eqn{t_5} or Laplace. \code{mixture_sd} gives the standard
deviation of the location mixture when the component law has standard deviation \code{sigma}.
}
\usage{
error_dist(name = c("normal", "t5", "laplace"), sigma = 1)
mixture_sd(pi, mu, sigma)
}
\arguments{
\item{name}{component law: \code{"normal"}, \code{"t5"} (Student \eqn{t} with 5 degrees of freedom) or \code{"laplace"}.}
\item{sigma}{standard deviation of the component law (positive scalar).}
\item{pi}{vector of mixing proportions (summing to one).}
\item{mu}{vector of locations, same length as \code{pi}.}
}
\value{
\code{error_dist}: a list with functions \code{r(n)} (random draws), \code{d(u)} (density) and
\code{p(u)} (distribution function), and elements \code{name} and \code{sigma}.
\code{mixture_sd}: a number, \eqn{\{\sigma^2 + \sum_j \pi_j(\mu_j - \bar\mu)^2\}^{1/2}}.
}
\examples{
e <- error_dist("laplace", sigma = 0.5)
sd(e$r(1e5))              # close to 0.5
mixture_sd(c(0.4, 0.6), c(0, 2), 0.5)
}
