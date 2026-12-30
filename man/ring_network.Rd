\name{ring_network}
\alias{ring_network}
\docType{data}
\title{Two synthetic baseline arrangements on a ring}
\description{
The same 120 vertices, edges and treatment assignments are paired with
two different arrangements of sixty zeros and sixty ones. The baselines
are fixed across assignments.
}
\usage{data(ring_network)}
\format{A list with five components.
\describe{
  \item{y}{Sixty zeros followed by sixty ones.}
  \item{z}{A treatment vector generated with \code{set.seed(4826)} and
  \code{rbinom(120, 1, 0.75)} using the default generator in R 4.4.2.}
  \item{p}{Design probability 0.75.}
  \item{edges}{Rows link consecutive vertices, including the final edge
  from 120 back to 1.}
  \item{y_paired}{The pattern 0, 0, 1, 1 repeated thirty times.}
}}
\details{
This example uses the two arrangements in Figure 1 of the manuscript
with a different probability and a fixed finite graph. A single assignment
illustrates the calculation. It cannot reproduce a limiting rejection rate.
}
\source{Synthetic example constructed for this package.}
\examples{
data(ring_network)
with(ring_network, spillover_test(y, z, p, edges))
with(ring_network, spillover_test(y_paired, z, p, edges))
}
\keyword{datasets}
