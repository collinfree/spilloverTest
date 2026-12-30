\name{spilloverTest-package}
\alias{spilloverTest-package}
\alias{spilloverTest}
\docType{package}
\title{Testing for spillovers onto controls in network experiments}
\description{
Use \code{\link{spillover_test}} to test for spillovers onto controls.
Treatment assignments must be independent with a common known probability.
The test uses a fixed undirected graph and offers two ways to assess
the score, a normal approximation and rescaled exposure permutations.
}
\details{
See \code{\link{spillover_variance}} for formulas and a short calculation.
The demonstration uses ten disjoint pairs and a ring to illustrate how
the arrangement of outcomes affects the estimated variance. Run it with
\code{demo("spillover", package = "spilloverTest")}.
}
\seealso{\code{\link{paired_network}}, \code{\link{ring_network}}}
\author{Collin Free}
\keyword{package}
